"""Reserved T3 retrieval for the confirmation tertiary analysis (analysis mask + three source DCE phases).

Runs only after the frozen primary confirmation has executed. Direct route only (trust_env=False
via the v4 helpers); T3 visits of the 148 reserved patients only; pCR is never read.
"""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import hashlib, json, sys, time
import pandas as pd
import pydicom
sys.path.insert(0, str(Path(__file__).resolve().parent))
import fetch_threshold_sensitivity_v4 as F

B = Path(__file__).resolve().parent
R = B.parents[1]
O = B / 'confirmation_v1'
T = O / 'tertiary'
RAW = R / 'data/raw/idc/ispy2_confirmation_tertiary_v1'
CAP = 12_000_000_000


def select():
    part = pd.read_csv(B / 'baseline_results/partition_manifest.csv')
    res = set(part.loc[part.role.eq('confirmation_reserved_not_scored'), 'canonical_patient_key']); assert len(res) == 148
    v = pd.read_csv(B / 'cohort/visits.csv')
    v = v[v.canonical_patient_key.isin(res) & v.visit.eq('T3') & v.valid_ftv_pe & ~v.duplicate_patient_visit]
    assert v.canonical_patient_key.is_unique and set(v.canonical_patient_key) == res
    return [dict(canonical_patient_key=r.canonical_patient_key, visit='T3', study_uid=r.study_uid, source_patient_id=r.source_patient_id,
                 source_ftv_pe_ml=float(r.ftv_pe_ml), pe_threshold_percent=float(r.pe_threshold_percent))
            for r in v.sort_values('canonical_patient_key').itertuples()]


def main():
    freeze = json.loads((O / 'freeze.json').read_text(encoding='utf-8'))
    assert all(hashlib.sha256((B / p).read_bytes()).hexdigest() == h for p, h in freeze['hashes'].items()), 'frozen inputs changed'
    assert (O / 'confirmation_result.json').exists(), 'primary confirmation must run first'
    T.mkdir(parents=True, exist_ok=True); RAW.mkdir(parents=True, exist_ok=True)
    rows = select()
    sp = T / 'reserved_t3_visits.json'
    if sp.exists(): assert json.loads(sp.read_text(encoding='utf-8'))['visits'] == rows
    else: sp.write_text(json.dumps(dict(visits=rows), indent=1), encoding='utf-8')
    idx = pd.read_parquet(R / 'data/metadata/ispy2/idc_series.parquet')
    mpath = T / 'retrieval_manifest.json'
    manifest = json.loads(mpath.read_text(encoding='utf-8')) if mpath.exists() else {}
    total = sum(m['bytes'] for m in manifest.values() if m.get('status') == 'complete')
    t0 = time.time()
    for n, r in enumerate(rows, 1):
        key = r['canonical_patient_key'] + '|T3'
        if manifest.get(key, {}).get('status') == 'complete': continue
        rec = dict(canonical_patient_key=r['canonical_patient_key'], visit='T3', study_uid=r['study_uid'])
        try:
            st = idx[idx.StudyInstanceUID.eq(r['study_uid'])]
            mrow = st[st.SeriesDescription.str.contains('Analysis Mask', case=False, na=False)]
            drow = st[st.SeriesDescription.str.contains('cropped: original DCE', case=False, na=False)]
            assert len(mrow) == 1 and len(drow) == 1, ('series count', len(mrow), len(drow))
            mrow, drow = mrow.iloc[0], drow.iloc[0]
            mobj = F.listing(mrow); assert len(mobj) == 1
            mask = F.fetch((mobj[0][0], RAW / str(mrow.crdc_series_uuid) / Path(mobj[0][0]).name, mobj[0][1]))
            ds = pydicom.dcmread(R / mask['file'], stop_before_pixels=True)
            assert str(ds.PatientID) == r['source_patient_id'] and str(ds.StudyInstanceUID) == r['study_uid']
            phases = [int(x) for x in ds[(0x117, 0x1035)].value]; assert len(set(phases)) == 3
            objs = F.listing(drow)
            with ThreadPoolExecutor(max_workers=8) as pool:
                heads = list(pool.map(F.header, objs))
            keep = [(u, s, tp) for u, s, tp in heads if tp in phases]
            nbytes = sum(s for _, s, _ in keep)
            assert total + nbytes <= CAP, 'byte cap reached'
            folder = RAW / str(drow.crdc_series_uuid)
            with ThreadPoolExecutor(max_workers=8) as pool:
                got = list(pool.map(F.fetch, [(u, folder / Path(u).name, s) for u, s, _ in keep]))
            tp = {u: t for u, _, t in heads}
            for g in got: g['TemporalPositionIdentifier'] = tp[g['url']]
            d0 = pydicom.dcmread(R / got[0]['file'], stop_before_pixels=True)
            assert str(d0.PatientID) == r['source_patient_id'] and str(d0.SeriesInstanceUID) == str(drow.SeriesInstanceUID)
            total += nbytes + mask['bytes']
            rec |= dict(status='complete', mask=mask, source_phases=phases, dce_objects=got, bytes=nbytes + mask['bytes'])
        except Exception as e:
            rec |= dict(status='failed', error=f'{type(e).__name__}: {e}')
        manifest[key] = rec
        mpath.write_text(json.dumps(manifest, indent=1), encoding='utf-8')
        print(json.dumps(dict(n=n, of=len(rows), status=rec['status'], GB=round(total / 1e9, 2),
                              minutes=round((time.time() - t0) / 60, 1), err=rec.get('error'))), flush=True)
    print(json.dumps(dict(done=sum(m['status'] == 'complete' for m in manifest.values()),
                          failed=[k for k, m in manifest.items() if m['status'] != 'complete'], GB=total / 1e9)), flush=True)


if __name__ == '__main__':
    main()
