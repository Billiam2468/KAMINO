"""
The KAMINO app:  python -m kneemeasure app

A small web server on this computer (standard library only -- nothing extra
to install) that opens in the browser. Nothing leaves the machine.

1. Setup: pick a segmentations folder and (optionally) a scans folder with
   the built-in folder browser. Each scan's knee side is found automatically
   (see project.py) or entered with L/R buttons.
2. Measure: runs every measurement, with progress. Results go to the
   user's cache folder (see project.results_dir).
3. QC, one step per landmark -- the tibial tuberosity, the tibial posterior
   condylar line and the trochlear sulcus (reference slice). Each starts with
   a prescreen grid where you pick the scans to look at closely (the rest get
   the automatic landmark accepted), then a review of those over the MRI when
   a scan is available. For the tuberosity, the axial series next to the
   scan (sorted/<code>/axial.nii.gz, usually the PD axial) can be shown
   instead of the Dixon: it usually reaches further down the tibia (see
   scans.AxialDisplay). Decisions are saved immediately to
   <root>/kneemeasure_review.json and applied by every later run. Each
   step leads on to the next.
4. Results: re-run the measurements with the decisions (only what changed),
   then the QC grids, with downloads of measurements.csv and the grids. Results are kept in the user's cache folder, not next to
   the scans (see project.results_dir).

`python -m kneemeasure review <pull>` opens a scan pull straight into review.
"""
import base64
import csv
import functools
import getpass
import glob
import io
import json
import os
import queue
import re
import shutil
import threading
import time
import traceback
import webbrowser
import zipfile
from collections import OrderedDict
from http.server import ThreadingHTTPServer, BaseHTTPRequestHandler
from urllib.parse import urlparse, unquote, parse_qs

import numpy as np

from . import __version__, GITHUB_REPO
from . import review as review_store
from . import landmark_export, stl_export, tt_tg, ttl, kra, trochlear_morphology
from .tibial_pcl import tpcl_at_slice, tpcl_from_points
from .trochlea import sulcus_on_slice
from .cache import file_sha1, code_fingerprint
from .landmarks import Landmarks
from .pipeline import TT_WINDOW_MIN_TIBIA_MM, MEASURES
from .project import Project, list_dir, shortcuts, load_recent, remember, suggest_scans_dir, find_sheet
from .runner import run_cohort
from .scans import DisplayScan, AxialDisplay, find_axial
from .volume import load_case, index_to_lps

STATIC = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'webapp')


class App:
    def __init__(self, reviewer=''):
        self.reviewer = reviewer or _login_name()
        self.last_request = time.time()      # for quitting once no browser tab is open (serve's idle_exit_minutes)
        self.project = None
        self.lock = threading.Lock()
        self.cases = OrderedDict()          # code -> loaded case (small LRU)
        self.rows, self.tibia_mm = {}, {}
        self.job = {'running': False, 'done': 0, 'total': 0, 'current': '', 'message': '', 'error': None}
        self.case_info_extra = None          # extra per-case result columns (e.g. a pull's segmentation_source)
        self.stop_server = None              # set by serve(): stops this app (a newer version taking over)
        self.stl_job = {'running': False, 'done': 0, 'total': 0, 'current': '', 'error': None}
        self.femur_lock = threading.Lock()   # one femur-length check at a time
        self.loading = {}                    # code -> Event while a case is being loaded
        self.thumbs = {s: {} for s in STEP_KEYS}  # step -> code -> prescreen crops (kept even if the case is evicted)
        self.max_cases = _cache_size()
        self.prefetch_q = queue.Queue()
        for _ in range(LOADERS):             # loading is mostly numpy/zlib work, which runs in parallel
            threading.Thread(target=self._prefetch_worker, daemon=True).start()

    # ---- project
    def open_project(self, segs_dir=None, scans_dir=None, project=None):
        p = project or Project(segs_dir=segs_dir, scans_dir=scans_dir or None)
        with self.lock:
            self.project = p
            self.cases.clear()
            for t in self.thumbs.values():
                t.clear()
        if segs_dir:
            remember(segs_dir, scans_dir)
        self._load_results()
        return self.project_state()

    def project_state(self):
        p = self.project
        if p is None:
            return {'project': None}
        data = review_store.load(p.review_file)
        reviews = data['cases']
        n = sum(1 for c in reviews.values() for k in review_store.LANDMARK_KEYS if k in c)
        return {'project': dict(p.summary(), n_decisions=n, trochlea_qc=review_store.trochlea_qc(data)),
                'cases': p.table(reviews), 'job': self.job}

    def set_trochlea_qc(self, value):
        """Which sulcus steps to show: 'cartilage', 'bone' or 'both' (saved with the decisions)."""
        p = self._require()
        with self.lock:
            data = review_store.load(p.review_file)
            review_store.set_trochlea_qc(data, value)
            review_store.save(p.review_file, data)
        return self.project_state()

    def start_over(self):
        """Remove every landmark decision (backed up first), so each scan
        goes back to its automatic landmarks; knee sides are kept."""
        p = self._require()
        with self.lock:
            n, backup = review_store.start_over(p.review_file)
            for t in self.thumbs.values():          # the tiles showed the decisions
                t.clear()
        return dict(self.project_state(), removed=n, backup=backup)

    def _require(self):
        if self.project is None:
            raise ValueError('open a segmentations folder first')
        return self.project

    def _load_results(self):
        p = self.project
        self.rows, self.tibia_mm = {}, {}
        m = os.path.join(p.out, 'measurements.csv')
        if os.path.exists(m):
            with open(m, newline='') as f:
                self.rows = {r['case']: r for r in csv.DictReader(f)}
        self.tibia_mm = {c: _num(r.get('tibia_length_mm')) for c, r in self.rows.items()}

    def set_side(self, code, side):
        p = self._require()
        p.set_side(code, side)
        with self.lock:
            self.cases.pop(code, None)
        return self.project_state()

    # ---- measuring
    def start_measure(self):
        p = self._require()
        missing = [c for c, (s, _) in p.sides.items() if not s]
        if missing:
            raise ValueError(f"set the knee side for {len(missing)} scan(s) first: {', '.join(missing[:8])}")
        if self.job['running']:
            return self.job

        def progress(done, total, name):
            self.job.update(done=done, total=total, current=name)

        def work():
            try:
                run_cohort(list(p.files.values()), p.out, sides=p.sides, cohort_name=p.name, jobs=MEASURE_JOBS,
                           quiet=True, reviews=review_store.load(p.review_file), progress=progress,
                           case_info=self.case_info_extra)
                self._load_results()
                self.job.update(running=False, message=f'Measured {len(p.files)} scans', error=None)
            except Exception as ex:
                traceback.print_exc()
                self.job.update(running=False, message='', error=str(ex))

        self.job = {'running': True, 'done': 0, 'total': len(p.files), 'current': '',
                    'message': 'Measuring...', 'error': None}
        threading.Thread(target=work, daemon=True).start()
        return self.job

    # ---- steps and results
    def steps_summary(self):
        """For each QC step: how many scans (with a knee side) have a
        decision, and of which kind."""
        p = self._require()
        rv = review_store.load(p.review_file)['cases']
        codes = [c for c in p.files if p.sides[c][0]]
        out = {}
        for step, key in STEP_KEYS.items():
            statuses = [((rv.get(c) or {}).get(key) or {}).get('status') for c in codes]
            by = {}
            for st in statuses:
                if st:
                    by[st] = by.get(st, 0) + 1
            out[step] = {'total': len(codes), 'decided': sum(by.values()), 'by_status': by}
        return out

    def results_state(self):
        """The results page: the last run's QC grid pages, and whether
        decisions changed since (so the results need updating)."""
        p = self._require()
        meas = os.path.join(p.out, 'measurements.csv')
        measured_at = os.path.getmtime(meas) if os.path.exists(meas) else None
        decided_at = os.path.getmtime(p.review_file) if os.path.exists(p.review_file) else None
        grids = []
        for key in [m.key for m in MEASURES] + ['overview']:
            pages = sorted(glob.glob(os.path.join(p.out, 'qc', f'{key}_grid*.png')), key=_page_number)
            if pages:
                grids.append({'key': key, 'title': GRID_TITLES.get(key, key),
                              'pages': [{'name': os.path.basename(f), 'v': int(os.path.getmtime(f))} for f in pages]})
        summary = p.summary()
        return {'name': p.name, 'measured_at': measured_at,
                'stale': bool(measured_at and decided_at and decided_at > measured_at),
                'old_code': _run_fingerprint(p.out) not in (None, code_fingerprint()),
                'has_landmarks': os.path.exists(os.path.join(p.out, '.kneemeasure', 'landmarks.json')),
                'n_to_measure': summary.get('n_to_measure'), 'grids': grids,
                'steps': self.steps_summary(), 'job': self.job}

    # ---- STL export
    def _stl_paths(self):
        p = self._require()
        safe = re.sub(r'[^A-Za-z0-9._-]+', '_', p.name).strip('_') or 'kamino'
        return os.path.join(p.out, f'{safe}_STLs.zip'), os.path.join(p.out, '.kneemeasure', 'stl_export.json')

    def stl_state(self):
        """The STL export: the running job, and the last export (when, its
        summary, and whether tubercle decisions changed since)."""
        p = self._require()
        zip_path, info_path = self._stl_paths()
        last = None
        if os.path.exists(zip_path) and os.path.exists(info_path):
            with open(info_path) as f:
                last = json.load(f)
            made = os.path.getmtime(zip_path)
            last['stale'] = bool(os.path.exists(p.review_file) and os.path.getmtime(p.review_file) > made)
        return {'job': self.stl_job, 'last': last, 'default_factor': stl_export.FEMUR_FACTOR,
                'factor_range': stl_export.FEMUR_FACTOR_RANGE}

    def femur_lengths(self):
        """Each scan's femur height in the scan and femoral width, for the SSM card's "how many
        femurs a cut fits" (stl_export.femur_cut_fits). Measured once per segmentation file
        (cached by its size and time, like the export measures them)."""
        p = self._require()
        path = os.path.join(p.out, '.kneemeasure', 'femur_lengths.json')
        with self.femur_lock:
            saved = {}
            if os.path.exists(path):
                with open(path) as f:
                    saved = json.load(f)
            key = {c: f'{os.path.getsize(f)}:{os.path.getmtime(f)}' for c, f in p.files.items() if os.path.exists(f)}
            todo = [c for c in key if (saved.get(c) or {}).get('key') != key[c]]
            if todo:
                from concurrent.futures import ProcessPoolExecutor
                args = [(p.files[c], p.sides[c][0]) for c in todo]
                with ProcessPoolExecutor(max_workers=MEASURE_JOBS) as ex:
                    for c, r in zip(todo, ex.map(stl_export._femur_length_job, args)):
                        saved[c] = dict(r, key=key[c])
                os.makedirs(os.path.dirname(path), exist_ok=True)
                with open(path, 'w') as f:
                    json.dump(saved, f)
        return {'cases': {c: {'femur_mm': saved[c]['femur_mm'], 'fw': saved[c]['fw']} for c in sorted(key)},
                'top_margin_mm': stl_export.FEMUR_TOP_MARGIN_MM}

    def start_stl_export(self, femur_factor=None):
        p = self._require()
        lo, hi = stl_export.FEMUR_FACTOR_RANGE
        try:
            factor = stl_export.FEMUR_FACTOR if femur_factor in (None, '') else float(femur_factor)
        except (TypeError, ValueError):
            raise ValueError('the femur cut must be a number, like 0.8')
        if not lo <= factor <= hi:
            raise ValueError(f'the femur cut must be between {lo:g} and {hi:g} x the femoral width')
        missing = [c for c, (s, _) in p.sides.items() if not s]
        if missing:
            raise ValueError(f"set the knee side for {len(missing)} scan(s) first: {', '.join(missing[:8])}")
        if self.stl_job['running']:
            return self.stl_state()
        zip_path, info_path = self._stl_paths()

        def progress(done, total, name):
            self.stl_job.update(done=done, total=total, current=name)

        def work():
            try:
                t0 = time.time()
                s = stl_export.export_project(p.files, {c: v[0] for c, v in p.sides.items()},
                                              review_store.load(p.review_file), zip_path, project_name=p.name,
                                              jobs=MEASURE_JOBS, progress=progress, femur_factor=factor)
                info = {'made_at': time.time(), 'seconds': round(time.time() - t0, 1), 'n': s['n'],
                        'tibia': s['tibia'], 'femur': s['femur'], 'troch_cut': s['troch_cut'], 'errors': s['errors'],
                        'zip_bytes': s['zip_bytes'], 'margin_mm': stl_export.MARGIN_MM,
                        'femur_factor': factor}
                os.makedirs(os.path.dirname(info_path), exist_ok=True)
                with open(info_path, 'w') as f:
                    json.dump(info, f, indent=1)
                self.stl_job.update(running=False, error=None)
            except Exception as ex:
                traceback.print_exc()
                self.stl_job.update(running=False, error=str(ex))

        self.stl_job = {'running': True, 'done': 0, 'total': len(p.files), 'current': '', 'error': None}
        threading.Thread(target=work, daemon=True).start()
        return self.stl_state()

    def landmarks_export(self):
        """The landmark training export of the last results (landmark_export): (zip name, folder
        name, landmarks.csv bytes, README bytes, [(segmentation file, path in the zip)])."""
        import nrrd
        p = self._require()
        path = os.path.join(p.out, '.kneemeasure', 'landmarks.json')
        if not os.path.exists(path):
            raise ValueError('no landmarks yet: update the results first')
        if os.path.exists(p.review_file) and os.path.getmtime(p.review_file) > os.path.getmtime(path):
            raise ValueError('decisions changed after the results were made: update the results first, '
                             'so the landmarks match them')
        with open(path) as f:
            saved = json.load(f)
        data = review_store.load(p.review_file)
        qc = review_store.trochlea_qc(data)
        names = landmark_export.names_for(qc)
        rows, files = [], []
        for case in sorted(saved):
            s = saved[case]
            if not os.path.exists(s['file']):
                continue
            seg_name = f'segmentations/{case}.nrrd'
            reviews = review_store.overrides_for(data, case)
            bottom = None
            if landmark_export.marked_on_axial(reviews):      # is the tuberosity below the segmented tibia?
                e = self.cases.get(case)
                if e and e.get('tibia_z'):
                    bottom = e['tibia_z'][0]
                else:
                    zs = np.where(load_case(s['file'], patella=False)['tibia'].any(axis=(0, 1)))[0]
                    bottom = int(zs.min()) if len(zs) else None
            header = landmark_export.header_3d(nrrd.read_header(s['file']))
            rows += landmark_export.rows_for_case(case, s['knee_side'], s['landmarks'], header, reviews, names,
                                                 seg_name, bottom)
            files.append((s['file'], seg_name))
        if not rows:
            raise ValueError('no landmarks to export')
        safe = re.sub(r'[^A-Za-z0-9._-]+', '_', p.name).strip('_') or 'kamino'
        folder = f'{safe}_landmarks'
        return f'{folder}.zip', folder, landmark_export.to_csv(rows), landmark_export.readme(rows, qc), files

    def download(self, what):
        """(bytes, content type, file name) of measurements.csv or a zip of every QC grid page."""
        p = self._require()
        safe = re.sub(r'[^A-Za-z0-9._-]+', '_', p.name).strip('_') or 'kamino'
        if what == 'measurements':
            path = os.path.join(p.out, 'measurements.csv')
            if not os.path.exists(path):
                raise ValueError('nothing measured yet')
            with open(path, 'rb') as f:
                return f.read(), 'text/csv', f'{safe}_measurements.csv'
        if what == 'qc':
            pages = sorted(f for f in glob.glob(os.path.join(p.out, 'qc', '*_grid*.png'))
                           if QC_NAME.match(os.path.basename(f)))
            if not pages:
                raise ValueError('no QC grids yet: update the results first')
            buf = io.BytesIO()
            with zipfile.ZipFile(buf, 'w', zipfile.ZIP_STORED) as z:     # PNGs are compressed already
                for f in pages:
                    z.write(f, os.path.join(f'{safe}_qc_grids', os.path.basename(f)))
            return buf.getvalue(), 'application/zip', f'{safe}_qc_grids.zip'
        raise KeyError(what)

    def qc_image(self, name):
        p = self._require()
        if not QC_NAME.match(name or ''):
            raise KeyError(name)
        path = os.path.join(p.out, 'qc', name)
        if not os.path.exists(path):
            raise KeyError(name)
        with open(path, 'rb') as f:
            return f.read()

    # ---- review
    def review_state(self, step='tt'):
        p = self._require()
        key = STEP_KEYS[step]
        rv = review_store.load(p.review_file)['cases']
        cases = []
        for code in p.files:
            t = (rv.get(code) or {}).get(key)
            row = self.rows.get(code, {})
            if step == 'tt':
                flag = self._flag(code, t)
                reason = 'maybe out of view' if flag else None
            elif step in ('sulcus', 'bone'):
                a = _num(row.get('sulcus_angle_deg' if step == 'sulcus' else 'sulcus_angle_bone_deg'))
                lo, hi = SULCUS_USUAL_DEG if step == 'sulcus' else BONE_SULCUS_USUAL_DEG
                reason = None if t or not self.rows else (
                    f"no automatic {'bony ' if step == 'bone' else ''}sulcus" if a is None
                    else (f'unusual angle ({a:.0f}°)' if not lo <= a <= hi else None))
                flag = bool(reason)
            else:
                k = _num(row.get('KRA_deg'))
                no_line = bool(self.rows) and k is None and 'tibial PCL not found' in (row.get('notes') or '')
                reason = None if t else ('no automatic line' if no_line else
                                         (f'unusual KRA ({k:+.0f}°)' if k is not None and abs(k) > KRA_UNUSUAL_DEG else None))
                flag = bool(reason)
            cases.append({'case': code, 'side': p.sides[code][0],
                          'status': t['status'] if t else 'unreviewed',
                          'flag_out_of_view': flag, 'flag': flag, 'flag_reason': reason,
                          'tt_tg': _num(row.get('TT_TG_mm')), 'kra': _num(row.get('KRA_deg')),
                          'ttl': _num(row.get('TTL')), 'sulcus_angle': _num(row.get('sulcus_angle_deg')),
                          'bone_sulcus_angle': _num(row.get('sulcus_angle_bone_deg')),
                          'tibia_mm': self.tibia_mm.get(code)})
        return {'pull': p.name, 'reviewer': self.reviewer, 'cases': cases, 'job': self.job, 'step': step,
                'measured': bool(self.rows), 'loaded': len(self.cases)}

    def _flag(self, code, reviewed):
        t = self.tibia_mm.get(code)
        return bool(t is not None and t < TT_WINDOW_MIN_TIBIA_MM and not reviewed)

    def _case(self, code):
        """The loaded case (cached). If the prefetcher is already loading it,
        wait for that instead of loading it twice."""
        p = self._require()
        if code not in p.files:
            raise KeyError(code)
        while True:
            with self.lock:
                if code in self.cases:
                    self.cases.move_to_end(code)
                    return self.cases[code]
                ev = self.loading.get(code)
                if ev is None:
                    ev = self.loading[code] = threading.Event()
                    break
            ev.wait()
        try:
            return self._load(code)
        finally:
            with self.lock:
                self.loading.pop(code, None)
            ev.set()

    def _load(self, code):
        p = self.project
        side = p.sides[code][0]
        if not side:
            raise ValueError(f'{code}: set the knee side on the setup page first')
        case = load_case(p.files[code], patella=False)
        lm = Landmarks(case, side)
        auto = lm.tuberosity_auto
        lm.pbcl, lm.tpcl_auto, lm.reference_slice_auto  # the landmarks the live values need, computed once
        troch = _trochlea_store(case)
        for k in ('bone', 'cartilage', 'patella'):  # not needed any more -- keep memory per scan small
            case[k] = None
        zs = np.where(case['tibia'].any(axis=(0, 1)))[0]
        ys = np.where(case['labels'].any(axis=(0, 2)))[0]
        xs = np.where(case['labels'].any(axis=(1, 2)))[0]
        scan, scan_note = None, None
        if p.scans.get(code):
            try:
                scan = DisplayScan(p.scans[code], case['header'], case['labels'].shape)
                scan_note = scan.note
            except Exception as ex:
                scan_note = f'scan not shown: {ex}'
        axial, axial_note = None, None
        if find_axial(p.scans.get(code)):
            try:
                axial = AxialDisplay(find_axial(p.scans[code]), case['header'], case['labels'].shape)
            except Exception as ex:
                axial_note = f'axial scan not shown: {ex}'
        entry = {'case': case, 'side': side, 'auto': auto, 'lm': lm, 'sha1': file_sha1(p.files[code]),
                 'tibia_z': (int(zs.min()), int(zs.max())) if len(zs) else None,
                 'y_extent': (int(ys.min()), int(ys.max())) if len(ys) else None,
                 'x_extent': (int(xs.min()), int(xs.max())) if len(xs) else None,
                 'troch': troch, 'scan': scan, 'scan_note': scan_note, 'axial': axial, 'axial_note': axial_note}
        thumbs = self._make_thumbs(code, entry)
        with self.lock:
            self.cases[code] = entry
            for step, t in thumbs.items():
                self.thumbs[step][code] = t
            while len(self.cases) > self.max_cases:
                self.cases.popitem(last=False)
        return entry

    def _make_thumbs(self, code, entry):
        """The prescreen crops of every step, showing the decisions made so far."""
        reviews = review_store.load(self.project.review_file)['cases'].get(code) or {}
        return {step: THUMBS[step](entry, reviews.get(key), reviews) for step, key in STEP_KEYS.items()}

    def prefetch(self, codes, everything=False):
        """Load these cases in the background, in this order, so opening
        them is instant. A new request replaces the previous queue (the
        reviewer moved on). Normally no more cases than fit in memory are
        queued; everything=True (prescreen) loads all of them once so every
        thumbnail exists, letting the oldest loaded cases be dropped again."""
        codes = [c for c in (codes or []) if self.project and c in self.project.files
                 and self.project.sides[c][0]]
        if everything:
            codes = [c for c in codes if c not in self.thumbs['tt']]
        else:
            codes = codes[:self.max_cases - 1]
        while True:
            try:
                self.prefetch_q.get_nowait()
            except queue.Empty:
                break
        for c in codes:
            self.prefetch_q.put((self.project, c))
        return {'queued': len(codes)}

    def _prefetch_worker(self):
        while True:
            project, code = self.prefetch_q.get()
            if project is not self.project:
                continue
            try:
                e = self._case(code)
                if any(code not in t for t in self.thumbs.values()):   # still loaded, tiles cleared (start over)
                    thumbs = self._make_thumbs(code, e)
                    with self.lock:
                        for step, t in thumbs.items():
                            self.thumbs[step].setdefault(code, t)
            except Exception:
                pass

    def _refresh_thumb(self, code, step):
        """Redraw one prescreen tile after its decision changed, so it shows
        the reviewed landmark. A cartilage sulcus decision also redraws the
        bony tile: its automatic points follow the cartilage's slice."""
        reviews = review_store.load(self.project.review_file)['cases'].get(code) or {}
        e = self._case(code)
        for s in (step, 'bone') if step == 'sulcus' else (step,):
            t = THUMBS[s](e, reviews.get(STEP_KEYS[s]), reviews)
            with self.lock:
                self.thumbs[s][code] = t

    def case_info(self, code, step='tt'):
        e = self._case(code)
        c, auto, sp = e['case'], e['auto'], e['case']['spacing']
        reviews = review_store.load(self.project.review_file)['cases'].get(code) or {}
        t = reviews.get('tuberosity')
        tp = e['lm'].tpcl_auto
        ref = e['lm'].reference_slice_auto
        tibia_mm = (e['tibia_z'][1] - e['tibia_z'][0] + 1) * sp[2] if e['tibia_z'] else None
        now = self.recompute(code)
        return {
            'case': code, 'side': e['side'], 'shape': list(c['labels'].shape), 'spacing': list(sp),
            'tibia_z': e['tibia_z'], 'y_extent': e['y_extent'], 'x_extent': e['x_extent'],
            'auto_point': list(auto['point']) if auto.get('point') else None,
            'auto_note': auto.get('note'),
            'search_window_z': [auto.get('distal_boundary_z'), auto.get('plateau_boundary_z')],
            'review': reviews.get(STEP_KEYS[step]), 'tibia_length_mm': tibia_mm,
            'tpcl_auto': _line(tp) if tp.get('theta') is not None else None,
            'tpcl_auto_note': tp.get('note'),
            'sulcus_auto': _sulcus(ref, e) if ref.get('z') is not None else None,
            'sulcus_auto_note': ref.get('note'),
            'trochlea_z': [e['troch'][0], e['troch'][0] + e['troch'][1].shape[2] - 1] if e['troch'] else None,
            'pbcl': _line(e['lm'].pbcl) if e['lm'].pbcl.get('theta') is not None else None,
            'flag_out_of_view': bool(tibia_mm is not None and tibia_mm < TT_WINDOW_MIN_TIBIA_MM and not t),
            'sulcus_review': now['sulcus'] if reviews.get('sulcus') else None,
            'cart_sulcus': now['sulcus'],        # the cartilage points the values use, drawn on the bony step
            'bone_auto': now['bone_auto'], 'bone_auto_note': now['bone_auto_note'],
            'bone_review': now['bone'] if reviews.get('sulcus_bone') else None,
            'values': now['values'],
            'has_scan': e['scan'] is not None, 'scan_note': e['scan_note'],
            'axial_z_below': e['axial'].z_below if e['axial'] is not None else None, 'axial_note': e['axial_note'],
            # grouped where the tuberosity is, so that part of a tilted axial shows one clean slice
            'axial_runs': e['axial'].slice_runs(*(auto['point'][:2] if auto.get('point') else ()))
                          if e['axial'] is not None else None,
        }

    def slice_data(self, code, plane, index, src='dixon', under=False):
        """One slice of the segmentation with the scan under it. src='axial':
        the axial series instead of the Dixon, with the axial view going
        down to z = -z_below and the sagittal one padded below the
        segmentation (see AxialDisplay). under=True (the Dixon's sagittal in
        the tuberosity step): the PD axial continues the image below the
        Dixon's bottom edge, where the Dixon stops but the PD axial goes on."""
        if plane not in ('axial', 'sagittal'):
            raise ValueError(plane)
        e = self._case(code)
        labels = e['case']['labels']
        scan = e['axial'] if src == 'axial' else e['scan']
        below = e['axial'].z_below if src == 'axial' and scan is not None else 0
        if (plane == 'sagittal' and src != 'axial' and under and scan is not None and e['axial'] is not None
                and e['axial'].z_below > 0):
            return self._dixon_over_axial(e, int(np.clip(index, 0, labels.shape[0] - 1)))
        axis = 2 if plane == 'axial' else 0
        index = int(np.clip(index, -below if plane == 'axial' else 0, labels.shape[axis] - 1))
        if plane == 'sagittal':
            sl = np.pad(labels[index, :, :], ((0, 0), (below, 0)))
        else:
            sl = labels[:, :, index] if index >= 0 else np.zeros(labels.shape[:2], dtype=labels.dtype)
        out = {'shape': list(sl.shape), 'data': _bytes(sl), 'scan': None, 'scan_shape': None}
        if scan is not None:
            img = scan.slice(plane, index)       # the axial: finer than the segmentation (AxialDisplay.factor)
            if src != 'axial':
                img = _upsample(img)
            out['scan'], out['scan_shape'] = _bytes(img), list(img.shape)
        return out

    def _dixon_over_axial(self, e, x):
        """The Dixon's sagittal slice x with the PD axial's below it, down to
        the PD axial's bottom: labels padded below the segmentation, the
        image at the Dixon's display resolution (3 x its voxels)."""
        labels, ax = e['case']['labels'], e['axial']
        below = ax.z_below
        sl = np.pad(labels[x, :, :], ((0, 0), (below, 0)))
        dixon = _upsample(e['scan'].slice('sagittal', x))                  # (3 ny, 3 nz)
        pd = ax.slice('sagittal', x)[:, :below]                            # (ny * f, below): z = -below ... -1
        k = dixon.shape[0] // labels.shape[1]                              # the Dixon's display factor (3)
        cols = np.minimum(((np.arange(dixon.shape[0]) + 0.5) / k * ax.factor).astype(int), pd.shape[0] - 1)
        pd = np.repeat(pd[cols], k, axis=1)                                # to (3 ny, 3 below)
        img = np.concatenate([pd, dixon], axis=1).astype(np.uint8)
        return {'shape': list(sl.shape), 'data': _bytes(sl), 'scan': _bytes(img), 'scan_shape': list(img.shape)}

    # ---- prescreen
    def thumbs_since(self, have, step='tt'):
        p = self._require()
        have = set(have or [])
        with self.lock:
            thumbs = self.thumbs[step]
            new = {c: t for c, t in thumbs.items() if c not in have and c in p.files}
            ready = set(thumbs)
        pending = [c for c in p.files if c not in ready and p.sides[c][0]]
        return {'thumbs': new, 'pending': pending, 'state': self.review_state(step)}

    def accept_auto(self, codes, step='tt', note='accepted at prescreen'):
        """Accept the automatic landmark for many scans at once (scans
        already decided, or without an automatic landmark, are left)."""
        p = self._require()
        key = STEP_KEYS[step]
        done, skipped = [], []
        with self.lock:
            data = review_store.load(p.review_file)
            for code in codes or []:
                t = self.thumbs[step].get(code)
                if (code not in p.files or not t or not t['auto']
                        or (data['cases'].get(code) or {}).get(key)):
                    skipped.append(code)
                    continue
                if step == 'tt':
                    review_store.set_tuberosity(data, code, 'accepted', point=t['auto'], reviewer=self.reviewer,
                                                note=note, auto_point=t['auto'], file_sha1=t['sha1'],
                                                point_lps_mm=t['auto_lps'])
                elif step in ('sulcus', 'bone'):
                    review_store.set_sulcus(data, code, 'accepted', t['auto'], auto=t['auto'], method='auto',
                                            reviewer=self.reviewer, note=note, file_sha1=t['sha1'], key=key)
                else:
                    review_store.set_tpcl(data, code, 'accepted', t['auto'], auto=t['auto'], method='auto',
                                          reviewer=self.reviewer, note=note, file_sha1=t['sha1'])
                done.append(code)
            review_store.save(p.review_file, data)
        for code in done if step == 'sulcus' else ():
            self._refresh_thumb(code, 'sulcus')            # the bony tiles follow the cartilage's slice
        return {'accepted': done, 'skipped': skipped}

    def tpcl_preview(self, code, z):
        """The line the 'use this slice' button would give, for drawing."""
        e = self._case(code)
        line = tpcl_at_slice(e['case'], e['side'], z)
        return {'line': _line(line) if line else None}

    def decide_tpcl(self, code, status, z=None, points=None, note=''):
        e = self._case(code)
        auto = e['lm'].tpcl_auto
        if status == 'accepted':
            if auto.get('theta') is None:
                raise ValueError('there is no automatic line to accept')
            line, method = auto, 'auto'
        elif points:
            if len(points) != 2:
                raise ValueError('click exactly two points')
            line, method = tpcl_from_points(e['case'], e['side'], points[0], points[1], z), 'points'
        else:
            line, method = tpcl_at_slice(e['case'], e['side'], z), 'slice'
            if line is None:
                raise ValueError("this slice doesn't show two posterior condyles -- click two points instead")
        with self.lock:
            data = review_store.load(self.project.review_file)
            review_store.set_tpcl(data, code, 'accepted' if status == 'accepted' else 'replaced', line,
                                  auto=auto if auto.get('theta') is not None else None, method=method,
                                  reviewer=self.reviewer, note=note, file_sha1=e['sha1'])
            review_store.save(self.project.review_file, data)
        self._refresh_thumb(code, 'tpcl')
        return self.recompute(code)

    def sulcus_preview(self, code, z, surface='cartilage'):
        """The sulcus and facet peaks the 'use this slice' button would give."""
        e = self._case(code)
        r = _sulcus_at(e, z, surface)
        return {'sulcus': _sulcus(r, e) if r else None}

    def decide_sulcus(self, code, status, z=None, points=None, note='', surface='cartilage'):
        """surface='bone': the bony sulcus step (decision key 'sulcus_bone')."""
        e = self._case(code)
        bone = surface == 'bone'
        if bone:
            cart_review = (review_store.load(self.project.review_file)['cases'].get(code) or {}).get('sulcus')
            auto = _bone_auto(e, cart_review) or {'z': None}
        else:
            auto = e['lm'].reference_slice_auto
        if status == 'accepted':
            if auto.get('z') is None:
                raise ValueError(f"there is no automatic {'bony ' if bone else ''}sulcus to accept")
            ref, method = auto, 'auto'
        elif points:
            if len(points) != 3:
                raise ValueError('click three points: the sulcus and the two facet peaks')
            # any order: the middle one from side to side is the sulcus, the outer two the facet peaks
            # (which is medial / lateral follows the knee side, as for the automatic peaks)
            a, s, b = sorted(([float(v) for v in pt[:2]] for pt in points), key=lambda p: p[0])
            if not a[0] < s[0] < b[0]:
                raise ValueError('the three points need to be side by side, not one above another')
            ref, method = {'z': int(z), 'sulcus': s, 'peak1': a, 'peak2': b}, 'points'
        else:
            ref, method = _sulcus_at(e, z, surface), 'slice'
            if ref is None:
                raise ValueError("no sulcus found on this slice -- click the three points instead")
        with self.lock:
            data = review_store.load(self.project.review_file)
            review_store.set_sulcus(data, code, 'accepted' if status == 'accepted' else 'replaced', ref,
                                    auto=auto if auto.get('z') is not None else None, method=method,
                                    reviewer=self.reviewer, note=note, file_sha1=e['sha1'],
                                    key='sulcus_bone' if bone else 'sulcus')
            review_store.save(self.project.review_file, data)
        self._refresh_thumb(code, 'bone' if bone else 'sulcus')
        return self.recompute(code)

    def decide(self, code, status, point=None, note='', source=None):
        """source='axial': the point was clicked on the axial series, so it
        may lie below the segmentation (negative z)."""
        e = self._case(code)
        if status == 'accepted':
            if not e['auto'].get('point'):
                raise ValueError('there is no automatic point to accept')
            point, source = e['auto']['point'], None
        has_point = point is not None and status in ('accepted', 'replaced')
        if has_point and not (-(e['axial'].z_below if source == 'axial' and e['axial'] else 0)
                              <= point[2] < e['case']['labels'].shape[2]):
            raise ValueError('the point is outside the scan')
        lps = index_to_lps(e['case']['header'], *point) if has_point else None
        with self.lock:
            data = review_store.load(self.project.review_file)
            review_store.set_tuberosity(
                data, code, status, point=point if has_point else None, reviewer=self.reviewer, note=note,
                auto_point=e['auto'].get('point'), file_sha1=e['sha1'], point_lps_mm=lps,
                source=source if has_point else None)
            review_store.save(self.project.review_file, data)
        self._refresh_thumb(code, 'tt')
        return self.recompute(code)

    def clear(self, code, step='tt'):
        with self.lock:
            data = review_store.load(self.project.review_file)
            review_store.clear_review(data, code, STEP_KEYS[step])
            review_store.save(self.project.review_file, data)
        self._refresh_thumb(code, step)
        return self.recompute(code)

    def recompute(self, code):
        """TT-TG / sTT-TG / TTL / KRA / trochlear values with the case's current
        reviews, from the already-loaded case and landmarks (same functions a
        full run uses)."""
        e = self._case(code)
        overrides = review_store.overrides_for(review_store.load(self.project.review_file), code)
        lm = Landmarks(e['case'], e['side'], overrides)
        for k in ('pbcl', 'tpcl_auto', 'reference_slice_auto', 'tuberosity_auto'):
            lm.__dict__[k] = getattr(e['lm'], k)
        bone_auto = _bone_auto(e, (overrides or {}).get('sulcus'))     # the app drops the full bone mask
        lm.__dict__['reference_slice_bone_auto'] = bone_auto or {
            'z': None, 'note': 'no bony groove on the cartilage sulcus slice'}
        values, notes = {}, {}
        for key, module in (('tt_tg', tt_tg), ('ttl', ttl), ('kra', kra), ('trochlea', trochlear_morphology)):
            r = module.compute(e['case'], lm)
            values.update(r['values'])
            notes[key] = r.get('note')
        tp, ref, bone = lm.tpcl, lm.reference_slice, lm.reference_slice_bone
        return {'values': {k: values.get(k) for k in ('TT_TG_mm', 'sTT_TG_mm', 'TTL', 'KRA_deg', 'sulcus_angle_deg',
                                                      'LTI_deg', 'trochlear_depth_mm', 'TT_TG_bone_mm',
                                                      'sulcus_angle_bone_deg', 'LTI_bone_deg', 'trochlear_depth_bone_mm')},
                'notes': notes, 'review': (overrides or {}).get('tuberosity'),
                'tpcl_review': (overrides or {}).get('tpcl'), 'sulcus_review': (overrides or {}).get('sulcus'),
                'bone_review': (overrides or {}).get('sulcus_bone'),
                'tpcl': _line(tp) if tp.get('theta') is not None else None,
                'sulcus': _sulcus(ref, e) if ref.get('z') is not None else None,
                'bone': _sulcus(bone, e) if bone.get('z') is not None else None,
                'bone_auto': _sulcus(bone_auto, e) if bone_auto else None,
                'bone_auto_note': None if bone_auto else (
                    'no cartilage sulcus slice' if ref.get('z') is None else
                    f"no bony groove found on the cartilage sulcus slice (z {ref['z']})")}


STEP_KEYS = {'tt': 'tuberosity', 'tpcl': 'tpcl', 'sulcus': 'sulcus', 'bone': 'sulcus_bone'}
QC_NAME = re.compile(r'^[a-z_]+_grid(_p\d+)?\.png$')    # the QC grid pages the results page may show
GRID_TITLES = {'overview': 'Segmentation overview', **{m.key: m.title for m in MEASURES}}
LOADERS = max(2, min(6, (os.cpu_count() or 4) // 2))   # background threads loading scans for review
MEASURE_JOBS = max(2, min(8, (os.cpu_count() or 4) // 2))   # processes measuring in parallel
KRA_UNUSUAL_DEG = 15.0      # prescreen pre-selects scans whose KRA is beyond +-this
SULCUS_USUAL_DEG = (140.0, 170.0)   # ... and whose sulcus angle is outside this (all pulls so far: 144-164)
BONE_SULCUS_USUAL_DEG = (130.0, 165.0)   # the same for the bony sulcus angle (121 cleaned knees: 125-160)


def _run_fingerprint(out):
    """The measurement code's fingerprint recorded by the run that made these results, or None."""
    try:
        with open(os.path.join(out, '.kneemeasure', 'run_info.json')) as f:
            return json.load(f).get('code_fingerprint')
    except Exception:
        return None


def _page_number(path):
    m = re.search(r'_p(\d+)\.png$', path)
    return int(m.group(1)) if m else 0


def _line(r):
    return {'z': int(r['z']), 'theta': float(r['theta']),
            'medial_pt': [float(v) for v in r['medial_pt']], 'lateral_pt': [float(v) for v in r['lateral_pt']]}


def _sulcus(r, entry):
    """A reference-slice result as drawn by the app: sulcus, facet peaks
    labelled medial / lateral (LEFT knee: lateral = larger x) and the angle."""
    sp = entry['case']['spacing']
    a, b = sorted(([float(v) for v in r['peak1'][:2]], [float(v) for v in r['peak2'][:2]]), key=lambda p: p[0])
    lateral, medial = (b, a) if entry['side'] == 'L' else (a, b)
    s = [float(v) for v in r['sulcus'][:2]]
    return {'z': int(r['z']), 'sulcus': s, 'peak1': [float(v) for v in r['peak1'][:2]],
            'peak2': [float(v) for v in r['peak2'][:2]], 'medial_pt': medial, 'lateral_pt': lateral,
            'angle': trochlear_morphology.compute_sulcus_angle_deg(s, medial, lateral, sp[:2])}


def _trochlea_store(case):
    """The femur bone (bit 1) and cartilage (bit 2) over the cartilage's
    slices, so a slice a reviewer picks can be re-detected after the full
    masks are dropped. (z0, array) or None."""
    zs = np.where(case['cartilage'].any(axis=(0, 1)))[0]
    if not len(zs):
        return None
    z0, z1 = int(zs.min()), int(zs.max()) + 1
    return z0, (case['bone'][:, :, z0:z1].astype(np.uint8) | (case['cartilage'][:, :, z0:z1].astype(np.uint8) << 1))


def _sulcus_at(entry, z, surface='cartilage'):
    """Facet peaks + sulcus re-detected on slice z (on the cartilage, or
    the femur bone), or None."""
    if entry['troch'] is None or z is None:
        return None
    z0, arr = entry['troch']
    z = int(z)
    if not z0 <= z < z0 + arr.shape[2]:
        return None
    sl = arr[:, :, z - z0]
    return sulcus_on_slice((sl & 1).astype(bool), (sl & 2).astype(bool), entry['case']['spacing'][0], z,
                           surface=surface)


def _bone_auto(entry, cart_review=None):
    """The automatic bony sulcus and facet peaks: found on the slice the
    cartilage values use (the cartilage decision's slice, else the automatic
    one), as Landmarks.reference_slice_bone_auto does. None if none."""
    z = cart_review['z'] if cart_review else entry['lm'].reference_slice_auto.get('z')
    return _sulcus_at(entry, z, 'bone')


def _sulcus_thumb(entry, review=None, reviews=None, margin_mm=8.0, bone=False):
    """The axial slice the automatic sulcus was found on (or the reviewed
    one, review: this step's decision), cropped to the front half of the
    femur (the trochlea), with the sulcus and the two facet peaks. bone=True:
    the bony sulcus, whose automatic points are on the cartilage decision's
    slice (reviews: every decision of the case)."""
    case, scan, lm = entry['case'], entry['scan'], entry['lm']
    labels, (sx, sy, sz) = case['labels'], case['spacing']
    ref = _bone_auto(entry, (reviews or {}).get('sulcus')) if bone else lm.reference_slice_auto
    auto = _sulcus(ref, entry) if ref and ref.get('z') is not None else None
    shown = _sulcus({'z': review['z'], 'sulcus': review['sulcus'], 'peak1': review['peaks'][0],
                     'peak2': review['peaks'][1]}, entry) if review else auto
    troch = entry['troch']
    z = shown['z'] if shown else (troch[0] + troch[1].shape[2] * 2 // 3 if troch else labels.shape[2] // 2)
    fem = labels[:, :, z] == 1
    xs, ys = np.where(fem.any(axis=1))[0], np.where(fem.any(axis=0))[0]
    if len(xs) == 0:
        xs, ys = np.array([0, labels.shape[0] - 1]), np.array([0, labels.shape[1] - 1])
    mx, my = int(margin_mm / sx), int(margin_mm / sy)
    x0, x1 = max(0, xs.min() - mx), min(labels.shape[0], xs.max() + mx + 1)
    y0, y1 = max(0, ys.min() - my), min(labels.shape[1], (ys.min() + ys.max()) // 2 + 1)
    lab = labels[x0:x1, y0:y1, z]
    img = scan.slice('axial', z)[x0:x1, y0:y1] if scan is not None else None
    crop = {'shape': list(lab.shape), 'data': _b64(lab), 'scan': _b64(img) if img is not None else None,
            'sulcus': None}
    if shown:
        crop['sulcus'] = [[p[0] - x0, p[1] - y0] for p in (shown['medial_pt'], shown['sulcus'], shown['lateral_pt'])]
    return {'side': entry['side'], 'spacing': [sx, sy, sz], 'auto': auto, 'sha1': entry['sha1'],
            'axial': crop, 'z': z, 'shown': shown, 'mine': _replaced(review)}


def _bone_thumb(entry, review=None, reviews=None):
    return _sulcus_thumb(entry, review, reviews, bone=True)


def _tpcl_thumb(entry, review=None, reviews=None, margin_mm=10.0):
    """The axial tibia slice the automatic TPCL was taken from (or the
    reviewed line's, review: the case's TPCL decision), cropped to the
    tibia, with the line's two condyle points (for drawing the line)."""
    case, scan, lm = entry['case'], entry['scan'], entry['lm']
    labels, (sx, sy, sz) = case['labels'], case['spacing']
    tp = lm.tpcl_auto
    auto = _line(tp) if tp.get('theta') is not None else None
    line = _line(review) if review else auto
    z = line['z'] if line else (int(np.mean(entry['tibia_z'])) if entry['tibia_z'] else labels.shape[2] // 2)
    tib = case['tibia'][:, :, z]
    xs, ys = np.where(tib.any(axis=1))[0], np.where(tib.any(axis=0))[0]
    if len(xs) == 0:
        xs, ys = np.array([0, labels.shape[0] - 1]), np.array([0, labels.shape[1] - 1])
    mx, my = int(margin_mm / sx), int(margin_mm / sy)
    x0, x1 = max(0, xs.min() - mx), min(labels.shape[0], xs.max() + mx + 1)
    y0, y1 = max(0, ys.min() - my), min(labels.shape[1], ys.max() + my + 1)
    lab = labels[x0:x1, y0:y1, z]
    img = scan.slice('axial', z)[x0:x1, y0:y1] if scan is not None else None
    crop = {'shape': list(lab.shape), 'data': _b64(lab), 'scan': _b64(img) if img is not None else None,
            'line': None}
    if line:
        crop['line'] = [[line['medial_pt'][0] - x0, line['medial_pt'][1] - y0],
                        [line['lateral_pt'][0] - x0, line['lateral_pt'][1] - y0]]
    return {'side': entry['side'], 'spacing': [sx, sy, sz], 'auto': auto, 'sha1': entry['sha1'],
            'axial': crop, 'z': z, 'shown': line, 'mine': _replaced(review)}


def _tuberosity_thumb(entry, review=None, reviews=None, half_mm=35.0, up_mm=55.0):
    """Small crops around the automatic tuberosity point for the prescreen
    grid: the axial slice through it and the sagittal slice through it (that
    one reaching down to the bottom of the scan when it's close, so a tibia
    cut off by the field of view is visible). review: the case's tuberosity
    decision -- the crops then go through the reviewed point instead (none
    is marked for not in view / misaligned), from the axial series when the
    point was clicked there (it may lie below the segmentation)."""
    case, auto = entry['case'], entry['auto']
    labels, (sx, sy, sz) = case['labels'], case['spacing']
    nx, ny, nz = labels.shape
    mark = review.get('point') if review else auto.get('point')
    on_axial = bool(mark and review and review.get('source') == 'axial' and entry['axial'] is not None)
    scan = entry['axial'] if on_axial else entry['scan']
    below, f = (scan.z_below, scan.factor) if on_axial else (0, 1)
    pt = mark or auto.get('point')
    if pt is None:                                   # no point: centre on the tibia
        tib = np.argwhere(case['tibia'])
        pt = tuple(int(v) for v in (tib.mean(axis=0) if len(tib) else (nx // 2, ny // 2, nz // 2)))
    x, y, z = int(round(pt[0])), int(round(pt[1])), int(pt[2])
    hx, hy, hz = int(half_mm / sx), int(half_mm / sy), int(half_mm / sz)
    x0, x1 = max(0, x - hx), min(nx, x + hx + 1)
    y0, y1 = max(0, y - hy), min(ny, y + hy + 1)
    # sagittal rows counted from the bottom of what's shown (the axial series may reach below slice 0)
    z0, z1 = max(0, z + below - hz), min(nz + below, z + below + int(up_mm / sz) + 1)   # more room above: the tubercle's profile

    def crop(plane):
        if plane == 'axial':
            lab = labels[x0:x1, y0:y1, z] if z >= 0 else np.zeros((x1 - x0, y1 - y0), dtype=labels.dtype)
            img = _coarsen(scan.slice('axial', z), f, f)[x0:x1, y0:y1] if scan is not None else None
            at = (pt[0] - x0, pt[1] - y0)
        else:
            lab = np.pad(labels[x, y0:y1, :], ((0, 0), (below, 0)))[:, z0:z1]
            img = _coarsen(scan.slice('sagittal', x), f, 1)[y0:y1, z0:z1] if scan is not None else None
            at = (pt[1] - y0, pt[2] + below - z0)
        return {'shape': list(lab.shape), 'data': _b64(lab), 'scan': _b64(img) if img is not None else None,
                'marker': [float(v) for v in at] if mark else None}

    tibia_mm = (entry['tibia_z'][1] - entry['tibia_z'][0] + 1) * sz if entry['tibia_z'] else None
    return {'side': entry['side'], 'spacing': [sx, sy, sz], 'auto_point': list(auto['point']) if auto.get('point') else None,
            'auto': list(auto['point']) if auto.get('point') else None,
            'auto_lps': index_to_lps(case['header'], *auto['point']) if auto.get('point') else None,
            'sha1': entry['sha1'], 'tibia_length_mm': tibia_mm,
            'scan_bottom_visible': not on_axial and z0 == 0 and entry['tibia_z'] is not None and entry['tibia_z'][0] == 0,
            'axial': crop('axial'), 'sagittal': crop('sagittal'),
            'values': None, 'mine': _replaced(review), 'on_axial': on_axial}


def _replaced(review):
    """Whether a decision put a reviewer's own landmark in (drawn in the review's colour)."""
    return bool(review and review.get('status') == 'replaced')


def _coarsen(img, fx, fy):
    """An axial-series slice (fx, fy times finer than the segmentation, see
    AxialDisplay) block-averaged back to the segmentation's voxels: fine
    pixels f*i ... f*i + f - 1 are centred on voxel i. The thumbnails are
    small, so they don't need the finer pixels."""
    if fx == fy == 1:
        return img
    a, b = img.shape[0] // fx, img.shape[1] // fy
    return np.rint(img[:a * fx, :b * fy].reshape(a, fx, b, fy).mean(axis=(1, 3))).astype(np.uint8)


THUMBS = {'tt': _tuberosity_thumb, 'tpcl': _tpcl_thumb, 'sulcus': _sulcus_thumb, 'bone': _bone_thumb}


def _cache_size(per_case_mb=60, share=0.25, floor=6, ceiling=300):
    """How many loaded scans to keep: a quarter of the free memory, at about
    60 MB per scan (measured: segmentation, tibia mask, display-ready MRI)."""
    try:
        with open('/proc/meminfo') as f:
            avail_kb = next(int(l.split()[1]) for l in f if l.startswith('MemAvailable'))
        return max(floor, min(ceiling, int(avail_kb / 1024 * share / per_case_mb)))
    except Exception:
        return 40


def _upsample(img, factor=3):
    """A Dixon slice made `factor` times finer by cubic (Catmull-Rom)
    interpolation, for display: the browser then only stretches it a little,
    which looks sharper than its own smoothing of the 0.9 mm voxels (blurry)
    or none (blocky). Four taps along each axis, a few ms per slice; fine
    pixel s is centred at (s + 0.5) / factor - 0.5, where the page expects."""
    out = img.astype(np.float32)
    for axis in (0, 1):
        idx, w = _cubic_taps(out.shape[axis], factor)
        out = sum(np.take(out, idx[k], axis=axis) * (w[k][:, None] if axis == 0 else w[k][None, :]) for k in range(4))
    return np.clip(np.rint(out), 0, 255).astype(np.uint8)


@functools.lru_cache(maxsize=16)
def _cubic_taps(n, factor):
    """For n samples made factor times finer: the 4 source indices (edges
    clamped) and Catmull-Rom weights of every output sample, each (4, n * factor)."""
    t = (np.arange(n * factor) + 0.5) / factor - 0.5
    i0 = np.floor(t).astype(int)
    idx, w = [], []
    for k in (-1, 0, 1, 2):
        d = np.abs(t - (i0 + k))
        w.append(np.where(d < 1, 1.5 * d ** 3 - 2.5 * d ** 2 + 1,
                          np.where(d < 2, -0.5 * d ** 3 + 2.5 * d ** 2 - 4 * d + 2, 0)).astype(np.float32))
        idx.append(np.clip(i0 + k, 0, n - 1))
    return np.array(idx), np.array(w)


def _bytes(a):
    return np.ascontiguousarray(a, dtype=np.uint8).tobytes()


def _b64(a):
    return base64.b64encode(_bytes(a)).decode()


def _login_name():
    try:
        return getpass.getuser()
    except Exception:
        return ''


def _num(v):
    try:
        return float(v)
    except (TypeError, ValueError):
        return None


def make_handler(app):
    class Handler(BaseHTTPRequestHandler):
        def log_message(self, *args):
            pass

        def _send(self, code, body, ctype='application/json', headers=None):
            data = body if isinstance(body, bytes) else json.dumps(body).encode()
            self.send_response(code)
            self.send_header('Content-Type', ctype)
            for k, v in (headers or {}).items():
                self.send_header(k, v)
            self.send_header('Content-Length', str(len(data)))
            self.send_header('Cache-Control', 'no-store')
            self.end_headers()
            self.wfile.write(data)

        def _route(self, method):
            app.last_request = time.time()
            url = urlparse(self.path)
            q = {k: v[0] for k, v in parse_qs(url.query).items()}
            parts = [unquote(s) for s in url.path.strip('/').split('/') if s]
            try:
                if method == 'GET' and not parts:
                    with open(os.path.join(STATIC, 'index.html'), 'rb') as f:
                        return self._send(200, f.read(), 'text/html; charset=utf-8')
                if parts[:1] != ['api']:
                    return self._send(404, {'error': 'not found'})
                p = parts[1:]
                body = {}
                if method == 'POST':
                    n = int(self.headers.get('Content-Length') or 0)
                    body = json.loads(self.rfile.read(n) or b'{}')
                if method == 'GET':
                    if p == ['fs']:
                        return self._send(200, list_dir(q.get('path')))
                    if p == ['version']:          # also the open page's once-a-minute "still here"
                        return self._send(200, {'app': 'kneemeasure', 'version': __version__, 'repo': GITHUB_REPO})
                    if p == ['places']:
                        return self._send(200, {'shortcuts': shortcuts(), 'recent': load_recent(limit=5)})
                    if p == ['suggest']:
                        segs = q.get('segs_dir', '')
                        scans = suggest_scans_dir(segs)
                        return self._send(200, {'scans_dir': scans, 'sheet': find_sheet(os.path.dirname(segs), scans)})
                    if p == ['project']:
                        return self._send(200, app.project_state())
                    if p == ['job']:
                        return self._send(200, app.job)
                    if p == ['loaded']:
                        return self._send(200, {'loaded': len(app.cases),
                                                'total': len(app.project.files) if app.project else 0})
                    if p == ['state']:
                        return self._send(200, app.review_state(q.get('step', 'tt')))
                    if p == ['steps']:
                        return self._send(200, app.steps_summary())
                    if p == ['results']:
                        return self._send(200, app.results_state())
                    if len(p) == 2 and p[0] == 'qc':
                        return self._send(200, app.qc_image(p[1]), 'image/png')
                    if p == ['stl_export']:
                        return self._send(200, app.stl_state())
                    if p == ['femur_lengths']:
                        return self._send(200, app.femur_lengths())
                    if p == ['download', 'stls']:          # large: streamed from disk, not read into memory
                        zip_path, _ = app._stl_paths()
                        if not os.path.exists(zip_path):
                            return self._send(404, {'error': 'no STL export yet'})
                        self.send_response(200)
                        self.send_header('Content-Type', 'application/zip')
                        self.send_header('Content-Disposition', f'attachment; filename="{os.path.basename(zip_path)}"')
                        self.send_header('Content-Length', str(os.path.getsize(zip_path)))
                        self.send_header('Cache-Control', 'no-store')
                        self.end_headers()
                        with open(zip_path, 'rb') as f:
                            shutil.copyfileobj(f, self.wfile, 1 << 20)
                        return
                    if p == ['download', 'landmarks']:     # large (the segmentations): a zip streamed as it's made
                        name, folder, table, readme, files = app.landmarks_export()
                        self.send_response(200)
                        self.send_header('Content-Type', 'application/zip')
                        self.send_header('Content-Disposition', f'attachment; filename="{name}"')
                        self.send_header('Cache-Control', 'no-store')
                        self.send_header('Connection', 'close')
                        self.end_headers()
                        with zipfile.ZipFile(self.wfile, 'w', zipfile.ZIP_STORED) as z:   # .nrrd is compressed already
                            z.writestr(f'{folder}/README.txt', readme)
                            z.writestr(f'{folder}/landmarks.csv', table)
                            for src, arc in files:
                                z.write(src, f'{folder}/{arc}')
                        self.close_connection = True
                        return
                    if len(p) == 2 and p[0] == 'download':
                        data, ctype, name = app.download(p[1])
                        return self._send(200, data, ctype, {'Content-Disposition': f'attachment; filename="{name}"'})
                    if len(p) == 2 and p[0] == 'case':
                        return self._send(200, app.case_info(p[1], q.get('step', 'tt')))
                    if len(p) == 4 and p[0] == 'case' and p[2] in ('axial', 'sagittal'):
                        # raw bytes (segmentation, then the scan), shapes in the headers: no base64 to decode
                        d = app.slice_data(p[1], p[2], int(p[3]), q.get('src', 'dixon'), q.get('under') == '1')
                        shape = lambda s: ','.join(str(v) for v in s) if s else ''
                        return self._send(200, d['data'] + (d['scan'] or b''), 'application/octet-stream',
                                          {'X-Shape': shape(d['shape']), 'X-Scan-Shape': shape(d['scan_shape'])})
                if method == 'POST':
                    if p == ['project']:
                        return self._send(200, app.open_project(body.get('segs_dir'), body.get('scans_dir')))
                    if p == ['prefetch']:
                        return self._send(200, app.prefetch(body.get('cases'), bool(body.get('everything'))))
                    if p == ['thumbs']:
                        return self._send(200, app.thumbs_since(body.get('have'), body.get('step', 'tt')))
                    if p == ['prescreen', 'accept']:
                        return self._send(200, app.accept_auto(body.get('cases'), body.get('step', 'tt')))
                    if len(p) == 3 and p[0] == 'case' and p[2] == 'tpcl_preview':
                        return self._send(200, app.tpcl_preview(p[1], body.get('z')))
                    if len(p) == 3 and p[0] == 'case' and p[2] == 'sulcus_preview':
                        return self._send(200, app.sulcus_preview(p[1], body.get('z')))
                    if len(p) == 3 and p[0] == 'case' and p[2] == 'bone_preview':
                        return self._send(200, app.sulcus_preview(p[1], body.get('z'), 'bone'))
                    if p == ['quit']:
                        # a newer KAMINO taking over (desktop.py). JSON only: a plain form on another web page
                        # can't send it, and the browser won't let a page's script send it to another site.
                        if 'application/json' not in (self.headers.get('Content-Type') or ''):
                            return self._send(400, {'error': 'quit needs a JSON request'})
                        if app.job['running'] or app.stl_job['running']:
                            return self._send(409, {'error': 'measuring or exporting: not stopping'})
                        self._send(200, {'stopping': True, 'version': __version__})
                        if app.stop_server:
                            threading.Thread(target=app.stop_server, daemon=True).start()
                        return
                    if p == ['settings']:
                        return self._send(200, app.set_trochlea_qc(body.get('trochlea_qc')))
                    if p == ['side']:
                        return self._send(200, app.set_side(body.get('case'), body.get('side')))
                    if p == ['start_over']:
                        return self._send(200, app.start_over())
                    if p == ['stl_export']:
                        return self._send(200, app.start_stl_export(body.get('femur_factor')))
                    if p in (['measure'], ['rebuild']):
                        return self._send(200, app.start_measure())
                    if len(p) == 3 and p[0] == 'case' and p[2] == 'decide':
                        if body.get('step') in ('sulcus', 'bone'):
                            return self._send(200, app.decide_sulcus(
                                p[1], body.get('status'), body.get('z'), body.get('points'), body.get('note', ''),
                                'bone' if body.get('step') == 'bone' else 'cartilage'))
                        if body.get('step') == 'tpcl':
                            return self._send(200, app.decide_tpcl(p[1], body.get('status'), body.get('z'),
                                                                   body.get('points'), body.get('note', '')))
                        return self._send(200, app.decide(p[1], body.get('status'), body.get('point'),
                                                          body.get('note', ''), body.get('source')))
                    if len(p) == 3 and p[0] == 'case' and p[2] == 'clear':
                        return self._send(200, app.clear(p[1], body.get('step', 'tt')))
                return self._send(404, {'error': 'not found'})
            except KeyError as e:
                return self._send(404, {'error': f'unknown scan {e}'})
            except Exception as e:
                traceback.print_exc()
                return self._send(400, {'error': str(e)})

        def do_GET(self):
            self._route('GET')

        def do_POST(self):
            self._route('POST')

    return Handler


def serve(project=None, segs_dir=None, scans_dir=None, port=8765, reviewer='', open_browser=True,
          case_info=None, any_port_if_busy=False, idle_exit_minutes=None):
    """Start the app. project: an already-built Project (opens in review);
    segs_dir/scans_dir: open that folder on the setup page; neither: empty
    setup page. any_port_if_busy: use a free port if `port` is taken.
    idle_exit_minutes: stop once no page has been open for that long (the
    page checks in every minute) and nothing is being measured -- for the
    packaged app, which has no window to close."""
    app = App(reviewer)
    app.case_info_extra = case_info
    start = '#setup'
    if project is not None:
        app.open_project(project=project)
        start = '#review'
    elif segs_dir:
        app.open_project(segs_dir, scans_dir)
    try:
        server = ThreadingHTTPServer(('127.0.0.1', port), make_handler(app))
    except OSError:
        if not any_port_if_busy:
            raise
        server = ThreadingHTTPServer(('127.0.0.1', 0), make_handler(app))
    app.stop_server = server.shutdown
    url = f'http://127.0.0.1:{server.server_address[1]}/{start}'
    print(f'KAMINO {__version__} is running at {url}')
    print('Everything stays on this computer. Press Ctrl+C here to stop it.')
    if open_browser:
        threading.Timer(0.5, lambda: webbrowser.open(url)).start()
    if idle_exit_minutes:
        def watch():
            while True:
                time.sleep(20)
                busy = app.job['running'] or app.stl_job['running']
                if not busy and time.time() - app.last_request > idle_exit_minutes * 60:
                    print(f'No KAMINO page open for {idle_exit_minutes} minutes -- stopping.')
                    server.shutdown()
                    return
        threading.Thread(target=watch, daemon=True).start()
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        pass
    finally:
        server.server_close()
