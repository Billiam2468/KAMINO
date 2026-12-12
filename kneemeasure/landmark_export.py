"""
The Results page's "Download landmarks": a zip for training a model to place
the reviewed landmarks, for one project --

    <project>_landmarks/
      README.txt                what's here and how the points are placed
      landmarks.csv             one row per scan and landmark
      segmentations/<case>.nrrd each scan's segmentation, as measured

Only the landmarks a person checks in the app: the tibial tuberosity, the
tibial posterior condylar line (2 points) and the sulcus with its facet
peaks (3 points; cartilage, bone or both, following the project's Trochlea
check setting). The points are the final ones, automatic or a reviewer's.

landmarks.csv columns: case, knee_side, segmentation, landmark, in_view,
i, j, k (voxel index in the segmentation file, array order, from 0) and
L_mm, P_mm, S_mm (patient LPS).

The tuberosity is the one landmark that can be missing: in_view = no, with
no coordinates, when a reviewer marked it not in view, or marked it on the
PD axial below the segmented tibia. A tuberosity marked on the PD axial
within the tibia's slices is on the segmentation and kept as a point. A
scan whose PD axial doesn't line up gets no tuberosity row (unknown).
"""
import csv
import io

import numpy as np

from .volume import _reoriented_to_raw_index

COLUMNS = ['case', 'knee_side', 'segmentation', 'landmark', 'in_view', 'i', 'j', 'k', 'L_mm', 'P_mm', 'S_mm']
TUBEROSITY = 'tibial tuberosity'
# the app's landmark label -> the exported name, in output order
TIBIA = {'tibial tuberosity': TUBEROSITY,
         'TPCL medial': 'tibial line medial condyle point',
         'TPCL lateral': 'tibial line lateral condyle point'}
CARTILAGE = {'trochlear groove / reference slice sulcus': 'sulcus',
             'reference slice medial facet peak': 'medial facet peak',
             'reference slice lateral facet peak': 'lateral facet peak'}
BONE = {'reference slice bony sulcus': 'bony sulcus',
        'reference slice bony medial facet peak': 'bony medial facet peak',
        'reference slice bony lateral facet peak': 'bony lateral facet peak'}


def names_for(trochlea_qc):
    """{app label: exported name} for a project's Trochlea check setting (cartilage | bone | both)."""
    out = dict(TIBIA)
    if trochlea_qc in ('cartilage', 'both'):
        out.update(CARTILAGE)
    if trochlea_qc in ('bone', 'both'):
        out.update(BONE)
    return out


def header_3d(header):
    """A segmentation header with a Slicer layered (4D) file's layer axis dropped."""
    if int(header.get('dimension', 3)) == 4:
        h = dict(header)
        h['space directions'] = np.asarray(header['space directions'][1:], dtype=float)
        h['sizes'] = np.asarray(header['sizes'][1:])
        return h
    return header


def marked_on_axial(reviews):
    t = (reviews or {}).get('tuberosity')
    return bool(t and t['status'] in ('accepted', 'replaced') and t.get('source') == 'axial')


def rows_for_case(case, side, landmarks, header, reviews, names, seg_name, tibia_bottom_z=None):
    """landmarks: [(measurement, label, (x, y, z) reoriented index, (L, P, S))] as
    measure_case gives them; header: the segmentation's (3D) header; reviews:
    this case's decisions; names: names_for(...); seg_name: the segmentation's
    path inside the zip; tibia_bottom_z: the segmented tibia's lowest slice
    (reoriented z), needed when the tuberosity was marked on the PD axial."""
    reviews = reviews or {}
    base = {'case': case, 'knee_side': side or '', 'segmentation': seg_name}
    found = {}
    for _, label, idx, lps in landmarks:
        name = names.get(label)
        if name is None or name in found:          # a point used by two measurements is listed once
            continue
        if name == TUBEROSITY and marked_on_axial(reviews):
            if tibia_bottom_z is None:
                raise ValueError(f'{case}: the tibia is needed to tell whether the tuberosity is in view')
            if idx[2] < tibia_bottom_z - 0.5:      # below the segmented tibia: not on the segmentation
                found[name] = dict(base, landmark=name, in_view='no')
                continue
        ijk = _reoriented_to_raw_index(header, *idx)
        found[name] = dict(base, landmark=name, in_view='yes',
                           i=round(float(ijk[0]), 2), j=round(float(ijk[1]), 2), k=round(float(ijk[2]), 2),
                           L_mm=round(float(lps[0]), 3), P_mm=round(float(lps[1]), 3), S_mm=round(float(lps[2]), 3))
    t = reviews.get('tuberosity')
    if TUBEROSITY not in found and t and t['status'] == 'not_in_view':
        found[TUBEROSITY] = dict(base, landmark=TUBEROSITY, in_view='no')
    order = list(names.values())
    return [found[n] for n in order if n in found]


def to_csv(rows):
    buf = io.StringIO()
    w = csv.DictWriter(buf, COLUMNS, extrasaction='ignore', lineterminator='\n')
    w.writeheader()
    w.writerows(rows)
    return buf.getvalue().encode()


def readme(rows, trochlea_qc):
    """README.txt for the zip, with this project's counts."""
    cases = sorted({r['case'] for r in rows})
    tt = {r['case']: r['in_view'] for r in rows if r['landmark'] == TUBEROSITY}
    n_yes = sum(v == 'yes' for v in tt.values())
    n_no = sum(v == 'no' for v in tt.values())
    n_missing = len(cases) - len(tt)
    names = list(dict.fromkeys(names_for(trochlea_qc).values()))
    sulcus_parts = []
    if trochlea_qc in ('cartilage', 'both'):
        sulcus_parts.append(CARTILAGE_METHOD)
    if trochlea_qc in ('bone', 'both'):
        sulcus_parts.append(BONE_METHOD)
    missing = (f'\n{n_missing} knee{"s have" if n_missing != 1 else " has"} no tuberosity row: the PD axial '
               "scan didn't line up with the segmentation, so we couldn't tell.\n") if n_missing else ''
    return README.format(
        n=len(cases), n_rows=len(names), landmark_list='\n'.join(f'        {n}' for n in names),
        n_yes=n_yes, n_no=n_no, missing=missing, sulcus_methods='\n'.join(sulcus_parts)).encode()


CARTILAGE_METHOD = """Cartilage sulcus (sulcus, medial and lateral facet peaks)
    We use the femur cartilage, not the bone. The literature measures the
    trochlea on the first axial image where the cartilage sulcus can be made
    out ("first definable cartilaginous sulcus", the slice where the medial
    facet begins to form; Dejour et al.). To make that repeatable we go down
    the femur one slice at a time from the top. On each slice we draw a convex
    hull around the cartilage in front of the femur and look for the gap
    between the hull and the cartilage. The deepest point of that gap is the
    sulcus and the two hull corners on either side are the facet peaks. The
    first slice where the groove is at least 2 mm deep is the one we use. If
    we get down to where the condyles split apart without finding one, the
    tool doesn't place the points and leaves them to the reviewer.
"""

BONE_METHOD = """Bony sulcus (bony sulcus, bony medial and lateral facet peaks)
    The same convex hull method on the femur bone instead of the cartilage,
    on the slice the cartilage sulcus picked (the reviewer can choose
    another slice).
"""

README = """KAMINO landmark training data
=============================

This folder has knee MRI segmentations and the landmark points we placed on
them. Every point in here was looked at and approved by a reviewer in KAMINO,
our measurement tool, either as placed automatically or after the
reviewer moved it.

What's in the folder
--------------------

segmentations/
    {n} knee segmentations, one per knee, named by case code. Labels:
        1 = femur bone
        2 = femur cartilage
        3 = patella bone
        4 = patella cartilage
        5 = tibia bone

landmarks.csv
    The landmark points. Every knee has these {n_rows} rows:
{landmark_list}

The tibial tuberosity is often below the bottom of the scan. When it is, that
row has in_view = no and the coordinates are blank. {n_yes} knees have the
tuberosity in view and {n_no} don't, so there are examples of both for training
the model to tell when it's missing.
{missing}
Columns in landmarks.csv
------------------------

case                 case code, matches the file name in segmentations/
knee_side            L or R
segmentation         path to that knee's segmentation
landmark             the point (see the list above)
in_view              yes or no (only the tuberosity is ever no)
i, j, k              voxel index in the segmentation file, counted from 0,
                     in the order the array is stored in the file
L_mm, P_mm, S_mm     the same point in patient coordinates (mm, LPS: +L is
                     the patient's left, +P is back, +S is up)

How the points are placed automatically
---------------------------------------

KAMINO places every point from the segmentation, then a reviewer checks it.
All of this is done on axial slices.

{sulcus_methods}
Tibial tuberosity
    The most anterior (frontmost) point of the tibial tuberosity. To keep the
    search on the front of the tibia, we fit a direction to the tibial shaft
    from the lowest slices of the segmentation and only search a strip of
    bone in line with the shaft. We skip the top 15 mm of the tibia and the
    bottom 5 mm of the segmentation, where the edges are less reliable.
    "Most anterior" is measured in true patient coordinates, not along the
    image grid. If several points are within 1 mm of the most anterior one,
    we take the most lateral of them, and then the middle of that column of
    points from top to bottom. If the scan stops above the tuberosity, the
    reviewer marks it as not in view.

Tibial line (posterior condylar line)
    A line touching the back of the medial and lateral tibial condyles. We
    start at the tibial plateau (the first slice from the top where the
    tibia reaches 90% of its widest cross-section) and go down until we
    find a slice with a clear notch at the back (at least 2 mm deep) between
    the two condyles. The two points are where a straight line touches the
    back of each condyle across that notch.

Other landmarks
---------------

We have plans to add more landmarks later. We started with these because
the measurements we rely on most (TT-TG, tibial tubercle lateralization,
knee rotation angle and the trochlear measurements) depend on them, and
those measurements are sensitive to small changes in where the points go.

No patient information is included. Case codes can't be linked back to a
patient without our key, which we keep.
"""
