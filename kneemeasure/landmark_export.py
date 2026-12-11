"""
Every landmark the measurements use, for one cohort, as one table -- the
Results page's "Download landmarks.csv" -- for training a model to place
the points, or checking them elsewhere. One row per scan and landmark:

    case, knee_side, measurement, landmark
    L_mm, P_mm, S_mm      scanner (patient LPS) millimetres
    i, j, k               voxel index in the segmentation <case>.nrrd -- the
                          same grid as the pipeline's sorted/<case>/water.nii.gz
                          (array order of the file; may be fractional; k may
                          be below 0 for a tuberosity marked on the PD axial,
                          which reaches below the Dixon)
    reviewed_landmark     the app review step that sets this point:
                          tuberosity / tibial line / cartilage sulcus / bony
                          sulcus, or empty for points always found automatically
    decision              accepted (the automatic point, confirmed), replaced
                          (a reviewer's own), automatic (no decision), or for the
                          tuberosity: not in view / doesn't line up (no point)
    how                   accepted in review / accepted at prescreen / clicked
                          point(s) / re-detected on a chosen slice
    marked_on             Dixon or PD axial (tuberosity)

A few points are the same point used by two measurements (e.g. PTLTR's
patella margin is the PW_max lateral end): each keeps its own row.
"""
import csv
import io

import numpy as np

from .volume import _reoriented_to_raw_index

COLUMNS = ['case', 'knee_side', 'measurement', 'landmark', 'L_mm', 'P_mm', 'S_mm', 'i', 'j', 'k',
           'reviewed_landmark', 'decision', 'how', 'marked_on']
REVIEWED = {'tuberosity': 'tuberosity', 'tpcl': 'tibial line', 'sulcus': 'cartilage sulcus',
            'sulcus_bone': 'bony sulcus'}


def review_key(label):
    """Which review decision sets a landmark (by its label), or None."""
    l = label.lower()
    if l == 'tibial tuberosity':
        return 'tuberosity'
    if l.startswith('tpcl '):
        return 'tpcl'
    if 'reference slice' in l or 'trochlear groove' in l:
        return 'sulcus_bone' if 'bony' in l else 'sulcus'
    return None


def _how(entry):
    if not entry:
        return ''
    if 'prescreen' in (entry.get('note') or ''):
        return 'accepted at prescreen'
    method = entry.get('method')
    if method == 'points':
        return 'clicked points'
    if method == 'slice':
        return 're-detected on a chosen slice'
    if entry['status'] == 'replaced':
        return 'clicked point'
    return 'accepted in review'


def header_3d(header):
    """A segmentation header with a Slicer layered (4D) file's layer axis dropped."""
    if int(header.get('dimension', 3)) == 4:
        h = dict(header)
        h['space directions'] = np.asarray(header['space directions'][1:], dtype=float)
        h['sizes'] = np.asarray(header['sizes'][1:])
        return h
    return header


def rows_for_case(case, side, landmarks, header, reviews):
    """landmarks: [(measurement, label, (x, y, z) reoriented index, (L, P, S))]
    as measure_case gives them; header: the segmentation's (3D) header;
    reviews: this case's review decisions."""
    reviews = reviews or {}
    out = []
    for measure, label, idx, lps in landmarks:
        key = review_key(label)
        entry = reviews.get(key) if key else None
        ijk = _reoriented_to_raw_index(header, *idx)
        row = {'case': case, 'knee_side': side or '', 'measurement': measure, 'landmark': label,
               'L_mm': round(float(lps[0]), 3), 'P_mm': round(float(lps[1]), 3), 'S_mm': round(float(lps[2]), 3),
               'i': round(float(ijk[0]), 2), 'j': round(float(ijk[1]), 2), 'k': round(float(ijk[2]), 2),
               'reviewed_landmark': REVIEWED.get(key, ''),
               'decision': (entry['status'] if entry else 'automatic') if key else '',
               'how': _how(entry) if key else ''}
        if key == 'tuberosity':
            row['marked_on'] = 'PD axial' if (entry or {}).get('source') == 'axial' else 'Dixon'
        out.append(row)
    t = reviews.get('tuberosity')
    if t and t['status'] in ('not_in_view', 'misaligned'):              # no point, but worth knowing
        out.append({'case': case, 'knee_side': side or '', 'measurement': 'tt_tg', 'landmark': 'tibial tuberosity',
                    'reviewed_landmark': 'tuberosity', 'how': _how(t),
                    'decision': 'not in view' if t['status'] == 'not_in_view' else "doesn't line up",
                    'marked_on': 'PD axial' if t['status'] == 'misaligned' else ''})
    return out


def to_csv(rows):
    buf = io.StringIO()
    w = csv.DictWriter(buf, COLUMNS, extrasaction='ignore')
    w.writeheader()
    w.writerows(rows)
    return buf.getvalue().encode()
