"""
STLs of every segmented structure, uncut and with the tibia and the femur
cut, for the Results page's "Export STLs" (one zip).

    KAMINO_STLs/
      Uncut/<code>/<code>_<side>_<structure>.stl     FEM-B, FEM-C, PAT-B, PAT-C, TIB-B
      Cut/<code>/...                                 the same, with TIB-B and FEM-B/FEM-C cut at their planes
      cut_planes.xlsx                                each scan's two cut planes, and why one wasn't cut

Surfaces: the same closed-surface conversion as 3D Slicer's default "Closed
Surface" and Knee-Segmentation-Pipeline's nrrd_to_stl.py (discrete flying
edges in voxel coordinates, Slicer's windowed-sinc smoothing with factor
0.5, then voxel -> patient mm, normals). Coordinates are patient LPS mm,
as Slicer expects in an STL.

The cut (the pipeline's tibia_cut.py rule): along the segmentation's own
slices -- the voxel layers closest to axial, exactly what KAMINO's axial
view scrolls through -- MARGIN_MM below the slice of the tibial tubercle
reviewed in the app. The cut tibia is the uncut tibia STL clipped by that
plane, with the cut face closed, so applying the spreadsheet's plane to the
uncut STL gives the same result. The plane lies on the boundary between two
voxel layers. A scan isn't cut (its tibia is kept whole in Cut/) without a
tubercle point: no decision, "not in view" or "doesn't line up", or a point
marked on the axial series at or below the bottom of the segmentation; with
less tibia below the tubercle than the margin it is "short" and kept whole.

The femur cut (for statistical shape modelling: the same relative level on
every femur, defined from the bone alone): along the scan's slices,
a factor x the femoral width (FW_mm, Chen) above the lowest point of the
uncut femur surface. The factor is chosen on the Results page (FEMUR_FACTOR
by default, the highest that cut every knee of the SSM cohort). On 198
knees 0.75 kept 97.5% (median 16 mm of shaft above the trochlea); on the
67-knee SSM cohort 0.8 cut every knee and 0.85 cut 64. Scaling with the
femur keeps the cut at the same proportion of every femur, which a fixed
distance doesn't. A scan whose
femur ends below the cut isn't cut (too short to use); a cut that passes
through the femoral cartilage is flagged. FEM-B and FEM-C are both clipped.
The goal is a robust, reproducible rule, not one that fits every scan.
"""
import datetime
import hashlib
import os
import shutil
import tempfile
import zipfile
from concurrent.futures import ProcessPoolExecutor

import numpy as np

from .labels import FEM_B, FEM_C, PAT_B, PAT_C, TIB_B
from .volume import read_segmentation

STRUCTURES = [('FEM-B', FEM_B), ('FEM-C', FEM_C), ('PAT-B', PAT_B), ('PAT-C', PAT_C), ('TIB-B', TIB_B)]
MARGIN_MM = 2.0
FEMUR_FACTOR = 0.8               # femur cut, by default: this x FW_mm above the femur's lowest point
FEMUR_FACTOR_RANGE = (0.5, 1.5)  # what the Results page accepts
FEMUR_TOP_MARGIN_MM = 1.0        # the cut must be at least this far below the top of the femur in the scan
SMOOTHING_FACTOR = 0.5           # 3D Slicer's default
WITH_POINT = ('accepted', 'replaced')

PLANE_COLUMNS = [
    ('code', 'Scan'), ('side', 'Knee side'), ('status', 'Tibia'), ('reason', 'Why not cut'),
    ('tuberosity', 'Tuberosity decision'),
    ('px', 'Plane point X (mm, LPS)'), ('py', 'Plane point Y (mm, LPS)'), ('pz', 'Plane point Z (mm, LPS)'),
    ('nx', 'Plane normal X (LPS)'), ('ny', 'Plane normal Y (LPS)'), ('nz', 'Plane normal Z (LPS)'),
    ('rx', 'Plane point R (mm, Slicer RAS)'), ('ra', 'Plane point A (mm, Slicer RAS)'),
    ('rs', 'Plane point S (mm, Slicer RAS)'),
    ('nr', 'Plane normal R (Slicer RAS)'), ('na', 'Plane normal A (Slicer RAS)'), ('ns', 'Plane normal S (Slicer RAS)'),
    ('margin_mm', 'Margin below the tubercle (mm)'),
    ('tx', 'Tubercle X (mm, LPS)'), ('ty', 'Tubercle Y (mm, LPS)'), ('tz', 'Tubercle Z (mm, LPS)'),
    ('tibia_below_mm', 'Tibia below the tubercle (mm)'), ('removed_mm', 'Tibia removed (mm)'),
    ('tubercle_slice', 'Tubercle slice (app z)'), ('kept_from_slice', 'Kept from slice (app z)'),
    ('marked_on', 'Tubercle marked on'), ('changed', 'Segmentation changed since the tubercle review'),
]
FEMUR_COLUMNS = [
    ('code', 'Scan'), ('side', 'Knee side'), ('status', 'Femur'), ('reason', 'Why not cut'),
    ('fw', 'Femoral width FW_mm (mm)'), ('factor', 'Factor'), ('height_mm', 'Cut above the lowest point of the femur (mm)'),
    ('px', 'Plane point X (mm, LPS)'), ('py', 'Plane point Y (mm, LPS)'), ('pz', 'Plane point Z (mm, LPS)'),
    ('nx', 'Plane normal X (LPS)'), ('ny', 'Plane normal Y (LPS)'), ('nz', 'Plane normal Z (LPS)'),
    ('rx', 'Plane point R (mm, Slicer RAS)'), ('ra', 'Plane point A (mm, Slicer RAS)'),
    ('rs', 'Plane point S (mm, Slicer RAS)'),
    ('nr', 'Plane normal R (Slicer RAS)'), ('na', 'Plane normal A (Slicer RAS)'), ('ns', 'Plane normal S (Slicer RAS)'),
    ('lx', 'Lowest point X (mm, LPS)'), ('ly', 'Lowest point Y (mm, LPS)'), ('lz', 'Lowest point Z (mm, LPS)'),
    ('femur_mm', 'Femur in the scan above its lowest point (mm)'), ('shaft_mm', 'Femur kept above the cartilage (mm)'),
    ('trochlea', 'Trochlea fully kept'),
]
RAS = np.array([-1.0, -1.0, 1.0])


# ------------------------------------------------------------ geometry --

def _grid(header):
    """(direction, origin, lps_flip): direction's columns are one voxel step
    along each file axis, in the file's space (mm); lps_flip turns that
    space into LPS (only LPS and RAS are handled)."""
    direction = np.asarray(header['space directions'], dtype=float).T
    origin = np.asarray(header['space origin'], dtype=float)
    space = str(header.get('space', 'left-posterior-superior')).lower()
    if space in ('left-posterior-superior', 'lps'):
        flip = np.array([1.0, 1.0, 1.0])
    elif space in ('right-anterior-superior', 'ras'):
        flip = np.array([-1.0, -1.0, 1.0])
    else:
        raise ValueError(f'unsupported space {space!r}')
    return direction, origin, flip


def plan_tibia_cut(labels, header, tuberosity, margin_mm=MARGIN_MM):
    """Where to cut one segmentation's tibia (labels in the file's own axis
    order). Returns a row of PLANE_COLUMNS keys plus 'plane': (point,
    normal) in LPS mm -- normal toward the part kept (the knee) -- or None
    when the tibia is kept whole."""
    row = {'margin_mm': margin_mm, 'plane': None}
    if not tuberosity:
        return dict(row, status='not cut', reason='no tubercle placed')
    row['tuberosity'] = tuberosity['status'].replace('_', ' ')
    if tuberosity['status'] not in WITH_POINT or not tuberosity.get('point_lps_mm'):
        why = {'not_in_view': 'tubercle marked not in view of the scan',
               'misaligned': "tubercle marked on an axial scan that doesn't line up"}
        return dict(row, status='not cut', reason=why.get(tuberosity['status'], 'no tubercle point'))
    row['marked_on'] = 'axial scan' if tuberosity.get('source') == 'axial' else 'Dixon'
    row['tubercle_slice'] = int(tuberosity['point'][2])
    tub = np.asarray(tuberosity['point_lps_mm'], dtype=float)
    row['tx'], row['ty'], row['tz'] = (round(float(v), 3) for v in tub)

    direction, origin, flip = _grid(header)
    point = tub * flip                                    # LPS -> the file's space
    axis = int(np.argmax(np.abs(direction[2, :])))        # the most vertical file axis: its layers are the slices
    up = direction[2, axis] > 0                           # index increases toward superior
    step_mm = float(np.linalg.norm(direction[:, axis]))
    k_tub = int(np.rint(np.linalg.solve(direction, point - origin)[axis]))

    other = tuple(a for a in range(3) if a != axis)
    slices = np.where((labels == TIB_B).any(axis=other))[0]
    if not len(slices):
        return dict(row, status='not cut', reason='no tibia in the segmentation')
    lowest = slices.min() if up else slices.max()
    below = (k_tub - lowest) if up else (lowest - k_tub)  # slices of tibia below the tubercle
    row['tibia_below_mm'] = round(float(below * step_mm), 1)
    if below <= 0:
        return dict(row, status='not cut', reason='tubercle at or below the bottom of the segmentation')
    n = int(round(margin_mm / step_mm))
    if below < n:
        return dict(row, status='not cut', reason=f'less than {margin_mm:g} mm of tibia below the tubercle',
                    removed_mm=0.0)

    first_kept = k_tub - n if up else k_tub + n
    ijk = (np.asarray(labels.shape, dtype=float) - 1) / 2
    ijk[axis] = first_kept - 0.5 if up else first_kept + 0.5   # the boundary between the last removed and first kept layer
    p = (origin + direction @ ijk) * flip
    normal = np.cross(direction[:, other[0]], direction[:, other[1]]) * flip
    toward_kept = direction[:, axis] * flip * (1 if up else -1)
    normal = normal / np.linalg.norm(normal) * np.sign(normal @ toward_kept)
    row.update(status='cut', reason='', plane=(p, normal), removed_mm=round(float((below - n) * step_mm), 1),
               kept_from_slice=row['tubercle_slice'] - n)
    _plane_cols(row, p, normal)
    return row


def slice_normal(header):
    """Unit normal of the scan's own slices (the layers of the most vertical
    file axis), in LPS, pointing superior."""
    direction, _, flip = _grid(header)
    axis = int(np.argmax(np.abs(direction[2, :])))
    other = [a for a in range(3) if a != axis]
    n = np.cross(direction[:, other[0]], direction[:, other[1]]) * flip
    n /= np.linalg.norm(n)
    return n * np.sign(n[2])


def _plane_cols(row, p, normal):
    row['px'], row['py'], row['pz'] = (round(float(v), 3) for v in p)
    row['nx'], row['ny'], row['nz'] = (round(float(v), 6) + 0.0 for v in normal)     # + 0.0: no -0.0
    row['rx'], row['ra'], row['rs'] = (round(float(v), 3) for v in p * RAS)
    row['nr'], row['na'], row['ns'] = (round(float(v), 6) + 0.0 for v in normal * RAS)


def plan_femur_cut(bone_mesh, cart_mesh, up, fw, factor=FEMUR_FACTOR):
    """Where to cut the femur: factor x fw above the lowest point of the
    uncut femur surface, along `up` (the slice normal, superior). Returns a
    FEMUR_COLUMNS row plus 'plane': (point, normal) in LPS mm -- normal
    toward the part kept (distal) -- or None when the femur is kept whole."""
    from vtkmodules.util.numpy_support import vtk_to_numpy
    row = {'factor': factor, 'plane': None, 'fw': None if fw is None else round(float(fw), 2)}
    if bone_mesh is None:
        return dict(row, status='not cut', reason='no femur in the segmentation')
    pts = vtk_to_numpy(bone_mesh.GetPoints().GetData())
    h = pts @ up
    low = pts[int(np.argmin(h))]
    lo, top = float(h.min()), float(h.max())
    row['lx'], row['ly'], row['lz'] = (round(float(v), 3) for v in low)
    row['femur_mm'] = round(top - lo, 1)
    if fw is None:
        return dict(row, status='not cut', reason='femoral width not found (no posterior condylar line)')
    height = factor * float(fw)
    row['height_mm'] = round(height, 2)
    if not femur_cut_fits(top - lo, fw, factor):
        return dict(row, status='not cut', reason='scan too short: the femur in the scan ends below the cut')
    centre = (pts.max(axis=0) + pts.min(axis=0)) / 2
    p = centre + (lo + height - centre @ up) * up                      # on the plane, above the femur's middle
    normal = -up                                                       # toward the part kept: the distal femur
    if cart_mesh is not None:
        cart_top = float((vtk_to_numpy(cart_mesh.GetPoints().GetData()) @ up).max())
        row['shaft_mm'] = round(lo + height - cart_top, 1)
        row['trochlea'] = 'yes' if cart_top <= lo + height else 'no: the cut passes through the femoral cartilage'
    row.update(status='cut', reason='', plane=(p, normal))
    _plane_cols(row, p, normal)
    return row


def femur_cut_fits(femur_mm, fw, factor):
    """Whether a factor x fw cut lies within a femur femur_mm tall in the scan (along the slices)."""
    return fw is not None and factor * float(fw) <= femur_mm - FEMUR_TOP_MARGIN_MM


def femur_length(path, side):
    """{'femur_mm': the uncut femur surface's height along the slices, 'fw': FW_mm}
    -- what decides whether a femur cut fits (femur_cut_fits), as the export
    measures it. None values when there's no femur."""
    labels, header, _ = read_segmentation(path)
    if not (labels == FEM_B).any():
        return {'femur_mm': None, 'fw': None}
    from vtkmodules.util.numpy_support import vtk_to_numpy
    direction, origin, flip = _grid(header)
    h = vtk_to_numpy(mask_to_mesh(labels == FEM_B, direction, origin, flip).GetPoints().GetData()) @ slice_normal(header)
    return {'femur_mm': float(h.max() - h.min()), 'fw': femoral_width(path, side)}


def _femur_length_job(args):
    try:
        return femur_length(*args)
    except Exception as e:
        return {'femur_mm': None, 'fw': None, 'error': f'{type(e).__name__}: {e}'}


def femoral_width(path, side):
    """KAMINO's FW_mm for one segmentation, or None."""
    from .femoral_width import compute
    from .landmarks import Landmarks
    from .volume import load_case
    case = load_case(path, patella=False)
    return compute(case, Landmarks(case, side or 'L'))['values']['FW_mm']


# --------------------------------------------------------------- meshes --

def mask_to_mesh(mask, direction, origin, flip, smoothing_factor=SMOOTHING_FACTOR):
    """One binary mask (file axis order) -> a smoothed closed surface in LPS
    mm, as nrrd_to_stl.mask_to_stl / 3D Slicer make it."""
    from vtkmodules.util.numpy_support import numpy_to_vtk
    from vtkmodules.vtkCommonDataModel import vtkImageData, vtkPolyData
    from vtkmodules.vtkCommonCore import VTK_UNSIGNED_CHAR
    from vtkmodules.vtkCommonMath import vtkMatrix4x4
    from vtkmodules.vtkCommonTransforms import vtkTransform
    from vtkmodules.vtkFiltersCore import vtkPolyDataNormals, vtkWindowedSincPolyDataFilter
    from vtkmodules.vtkFiltersGeneral import vtkDiscreteFlyingEdges3D, vtkTransformFilter

    m = np.transpose(mask > 0, (2, 1, 0)).astype(np.uint8)           # -> [z, y, x]: file axis 0 runs fastest
    nz, ny, nx = m.shape
    image = vtkImageData()
    image.SetExtent(-1, nx, -1, ny, -1, nz)                          # padded, keeping the voxel indices
    image.SetOrigin(0, 0, 0)
    image.SetSpacing(1, 1, 1)
    image.GetPointData().SetScalars(numpy_to_vtk(np.pad(m, 1).ravel(order='C'), deep=True,
                                                 array_type=VTK_UNSIGNED_CHAR))
    fe = vtkDiscreteFlyingEdges3D()
    fe.SetInputData(image)
    fe.SetValue(0, 1)
    fe.ComputeGradientsOff()
    fe.ComputeNormalsOff()
    fe.Update()

    sm = vtkWindowedSincPolyDataFilter()                             # in voxel coordinates, as Slicer does
    sm.SetInputData(fe.GetOutput())
    sm.SetNumberOfIterations(int(20 + 40 * smoothing_factor))
    sm.SetPassBand(10 ** (-4 * smoothing_factor))
    sm.BoundarySmoothingOff()
    sm.FeatureEdgeSmoothingOff()
    sm.NonManifoldSmoothingOn()
    sm.NormalizeCoordinatesOn()
    sm.Update()

    ijk_to_lps = np.eye(4)
    ijk_to_lps[:3, :3] = np.diag(flip) @ direction
    ijk_to_lps[:3, 3] = flip * origin
    mat = vtkMatrix4x4()
    for i in range(4):
        for j in range(4):
            mat.SetElement(i, j, ijk_to_lps[i, j])
    tr = vtkTransform()
    tr.SetMatrix(mat)
    tf = vtkTransformFilter()
    tf.SetInputData(sm.GetOutput())
    tf.SetTransform(tr)
    tf.Update()
    out = vtkPolyData()
    out.DeepCopy(_normals(tf.GetPolyDataOutput(), vtkPolyDataNormals))
    return out


def _normals(mesh, vtkPolyDataNormals=None):
    if vtkPolyDataNormals is None:
        from vtkmodules.vtkFiltersCore import vtkPolyDataNormals
    n = vtkPolyDataNormals()
    n.SetInputData(mesh)
    n.ConsistencyOn()
    n.SplittingOff()
    n.AutoOrientNormalsOn()          # a clip turns a reflecting transform (det < 0) inside out otherwise
    n.Update()
    return n.GetOutput()


def clip_mesh(mesh, point, normal):
    """The part of a closed surface on the side `normal` points to, with
    the cut face closed (vtkClipClosedSurface)."""
    from vtkmodules.vtkCommonDataModel import vtkPlane, vtkPlaneCollection, vtkPolyData
    from vtkmodules.vtkFiltersGeneral import vtkClipClosedSurface
    plane = vtkPlane()
    plane.SetOrigin(*[float(v) for v in point])
    plane.SetNormal(*[float(v) for v in normal])
    planes = vtkPlaneCollection()
    planes.AddItem(plane)
    clip = vtkClipClosedSurface()
    clip.SetInputData(mesh)
    clip.SetClippingPlanes(planes)
    clip.GenerateFacesOn()
    clip.TriangulationErrorDisplayOff()
    clip.Update()
    out = vtkPolyData()
    out.DeepCopy(_normals(clip.GetOutput()))
    return out


def write_stl(mesh, path):
    from vtkmodules.vtkFiltersCore import vtkTriangleFilter
    from vtkmodules.vtkIOGeometry import vtkSTLWriter
    tri = vtkTriangleFilter()                 # the clip's cap can be a polygon: STL holds triangles only
    tri.SetInputData(mesh)
    tri.Update()
    w = vtkSTLWriter()
    w.SetFileName(path)
    w.SetInputData(tri.GetOutput())
    w.SetFileTypeToBinary()
    w.Write()


# ---------------------------------------------------------------- export --

def _sha1(path):
    h = hashlib.sha1()
    with open(path, 'rb') as f:
        for block in iter(lambda: f.read(1 << 20), b''):
            h.update(block)
    return h.hexdigest()


def export_case(path, code, side, tuberosity, out_dir, margin_mm=MARGIN_MM, fw='compute', femur_factor=FEMUR_FACTOR):
    """Write one scan's uncut and cut STLs under out_dir/Uncut/<code>/ and
    out_dir/Cut/<code>/. Returns {'code', 'side', 'tibia': its PLANE_COLUMNS
    row, 'femur': its FEMUR_COLUMNS row, 'structures'}. fw: the femoral width
    (computed with KAMINO's FW_mm by default)."""
    labels, header, _ = read_segmentation(path)
    tibia = dict(plan_tibia_cut(labels, header, tuberosity, margin_mm), code=code, side=side or '')
    if tuberosity and tuberosity.get('file_sha1'):
        tibia['changed'] = 'yes' if _sha1(path) != tuberosity['file_sha1'] else 'no'
    direction, origin, flip = _grid(header)
    meshes = {name: mask_to_mesh(labels == label, direction, origin, flip)
              for name, label in STRUCTURES if (labels == label).any()}
    if fw == 'compute':
        fw = femoral_width(path, side) if 'FEM-B' in meshes else None
    femur = dict(plan_femur_cut(meshes.get('FEM-B'), meshes.get('FEM-C'), slice_normal(header), fw, femur_factor),
                 code=code, side=side or '')
    prefix = f'{code}_{side}' if side else code
    for kind in ('Uncut', 'Cut'):
        os.makedirs(os.path.join(out_dir, kind, code), exist_ok=True)
    for name, mesh in meshes.items():
        write_stl(mesh, os.path.join(out_dir, 'Uncut', code, f'{prefix}_{name}.stl'))
        plane = tibia['plane'] if name == 'TIB-B' else femur['plane'] if name in ('FEM-B', 'FEM-C') else None
        write_stl(clip_mesh(mesh, *plane) if plane is not None else mesh,
                  os.path.join(out_dir, 'Cut', code, f'{prefix}_{name}.stl'))
    tibia.pop('plane', None)
    femur.pop('plane', None)
    return {'code': code, 'side': side or '', 'tibia': tibia, 'femur': femur, 'structures': list(meshes)}


def _export_case_job(args):
    try:
        return export_case(*args)
    except Exception as e:                      # one bad scan doesn't stop the export
        path, code, side = args[:3]
        return {'code': code, 'side': side or '', 'error': f'{type(e).__name__}: {e}', 'structures': [],
                'tibia': {'code': code, 'side': side or '', 'status': 'error'},
                'femur': {'code': code, 'side': side or '', 'status': 'error'}}


def write_planes_xlsx(rows, path, project_name='', femur_factor=FEMUR_FACTOR):
    """cut_planes.xlsx: a "Tibia cut planes" and a "Femur cut planes" sheet (one row per scan) and "How to use"."""
    from openpyxl import Workbook
    from openpyxl.styles import Alignment, Font
    wb = Workbook()
    for i, (title, key, cols, wide) in enumerate((('Tibia cut planes', 'tibia', PLANE_COLUMNS, 'D'),
                                                  ('Femur cut planes', 'femur', FEMUR_COLUMNS, 'D'))):
        ws = wb.active if i == 0 else wb.create_sheet()
        ws.title = title
        ws.append([t for _, t in cols])
        for c in ws[1]:
            c.font = Font(bold=True)
            c.alignment = Alignment(wrap_text=True, vertical='top')
        for r in rows:
            ws.append([r[key].get(k, '') for k, _ in cols])
        ws.freeze_panes = 'B2'
        for col in ws.columns:
            ws.column_dimensions[col[0].column_letter].width = 14
        ws.column_dimensions[wide].width = 42
        ws.row_dimensions[1].height = 45

    how = wb.create_sheet('How to use')
    lines = [
        f'Cut planes{" for " + project_name if project_name else ""}, made by KAMINO on '
        f'{datetime.date.today().isoformat()}.',
        '',
        'Uncut/ has every structure as segmented; Cut/ has the same STLs with the tibia (TIB-B) and the femur (FEM-B '
        'and FEM-C) cut by the planes on the "Tibia cut planes" and "Femur cut planes" sheets. Applying a plane to the '
        'uncut STLs gives the same cut STLs.',
        '',
        'Tibia: along the scan\'s own axial slices, '
        f'{MARGIN_MM:g} mm below the slice of the tibial tubercle reviewed in KAMINO (on the boundary between two slices).',
        f'Femur: along the scan\'s own axial slices, {femur_factor:g} x the femoral width (FW_mm: the femur\'s extent '
        'along the posterior condylar line, on that line\'s slice; Chen 2024) above the lowest point of the uncut femur '
        'surface. It scales with the femur, so every femur is cut at the same relative level. The goal is a robust, '
        'reproducible cut for shape modelling, not one that fits every scan.',
        'Plane point: a point on the plane. Plane normal: a unit vector perpendicular to it, pointing toward the part '
        'that is KEPT (toward the knee: up for the tibia, down for the femur). Everything on the other side is removed.',
        '',
        'Coordinates: the STL files are in patient LPS millimetres (x toward the patient\'s left, y toward posterior, '
        'z toward superior), the coordinates written in the files. Use the LPS columns with any software that reads '
        'the STL coordinates directly.',
        '3D Slicer shows RAS coordinates (R and A are -x and -y): use the RAS columns there. In Slicer: load the uncut '
        'STL, add a Markups plane, set its center to the RAS plane point and its normal to the RAS normal, then use '
        'Dynamic Modeler > Plane cut and keep the side the normal points to.',
        '',
        '"not cut": the reason column says why, and that bone is the same in Cut/ as in Uncut/. Tibia: no tubercle '
        'placed, marked not in view, an axial scan that doesn\'t line up, or too little tibia below the tubercle '
        '(place the tubercle in KAMINO\'s tuberosity step and export again). Femur: the scan is too short (the femur '
        'in it ends below the cut), or no femoral width.',
        '"Trochlea fully kept" = no: the femur cut passes through the femoral cartilage; check that scan.',
        '"Segmentation changed since the tubercle review" = yes: the segmentation file was edited after the tubercle '
        'was placed; check the tibia cut.',
    ]
    for line in lines:
        how.append([line])
    how.column_dimensions['A'].width = 120
    for row in how.iter_rows():
        row[0].alignment = Alignment(wrap_text=True, vertical='top')
    wb.save(path)


def export_project(files, sides, reviews, out_zip, project_name='', jobs=1, progress=None, margin_mm=MARGIN_MM,
                   femur_factor=FEMUR_FACTOR):
    """Every scan's STLs (files: code -> segmentation path; sides: code ->
    'L'/'R'; reviews: the kneemeasure_review.json data) into one zip at
    out_zip. Returns a summary: {'n', 'tibia' and 'femur': {'cut': n, 'not_cut':
    [(code, reason)]}, 'troch_cut': [codes whose femur cut passes through the
    cartilage], 'errors': [(code, reason)], 'zip_bytes', 'rows'}."""
    cases = reviews.get('cases', {}) if reviews else {}
    os.makedirs(os.path.dirname(os.path.abspath(out_zip)), exist_ok=True)
    work = tempfile.mkdtemp(prefix='kamino_stls_', dir=os.path.dirname(os.path.abspath(out_zip)))
    root = os.path.join(work, 'KAMINO_STLs')
    os.makedirs(root)
    try:
        args = [(files[c], c, sides.get(c), (cases.get(c) or {}).get('tuberosity'), root, margin_mm, 'compute', femur_factor)
                for c in sorted(files)]
        rows = []
        if jobs > 1 and len(args) > 1:
            with ProcessPoolExecutor(max_workers=jobs) as ex:
                for r in ex.map(_export_case_job, args):
                    rows.append(r)
                    if progress:
                        progress(len(rows), len(args), r['code'])
        else:
            for a in args:
                rows.append(_export_case_job(a))
                if progress:
                    progress(len(rows), len(args), a[1])
        write_planes_xlsx(rows, os.path.join(root, 'cut_planes.xlsx'), project_name, femur_factor)
        tmp_zip = out_zip + '.part'
        with zipfile.ZipFile(tmp_zip, 'w', zipfile.ZIP_DEFLATED, compresslevel=6) as z:
            for d, _, names in os.walk(root):
                for name in sorted(names):
                    full = os.path.join(d, name)
                    z.write(full, os.path.relpath(full, work))
        os.replace(tmp_zip, out_zip)
    finally:
        shutil.rmtree(work, ignore_errors=True)
    def bone(key):
        return {'cut': sum(r[key].get('status') == 'cut' for r in rows),
                'not_cut': [(r['code'], r[key]['reason']) for r in rows if r[key].get('status') == 'not cut']}
    return {'n': len(rows), 'tibia': bone('tibia'), 'femur': bone('femur'),
            'troch_cut': [r['code'] for r in rows if str(r['femur'].get('trochlea', '')).startswith('no')],
            'errors': [(r['code'], r['error']) for r in rows if r.get('error')],
            'zip_bytes': os.path.getsize(out_zip), 'rows': rows, 'femur_factor': femur_factor}
