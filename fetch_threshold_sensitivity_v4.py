"""Threshold-sensitivity v4: fixed development sample, mask + three source DCE phases.

Direct route only (trust_env=False), development patients only, never reads pCR.
"""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import hashlib, io, json, threading, time
import xml.etree.ElementTree as ET
import numpy as np
import pandas as pd
import pydicom, requests

B = Path(__file__).resolve().parent
R = B.parents[1]
O = B / 'threshold_sensitivity_v4'
RAW = R / 'data/raw/idc/ispy2_threshold_v4'
PROTOCOL = B / 'THRESHOLD_SENSITIVITY_V4_2026-11-07.md'
CAP = 20_000_000_000
SEED = 20261107
LOCAL = threading.local()


def http():
    if not hasattr(LOCAL, 's'):
        LOCAL.s = requests.Session(); LOCAL.s.trust_env = False
    return LOCAL.s


def get(url, params=None, headers=None):
    for attempt in range(5):
        try:
            r = http().get(url, params=params, headers=headers, timeout=(12, 60)); r.raise_for_status()
            return r
        except (requests.ConnectionError, requests.Timeout, requests.HTTPError):
            if attempt == 4: raise
            time.sleep(1.5 * (attempt + 1))


def sha(b):
    return hashlib.sha256(b).hexdigest()


def listing(row):
    base = 'https://s3.amazonaws.com/' + str(row.aws_bucket)
    params = {'list-type': '2', 'prefix': str(row.crdc_series_uuid) + '/', 'max-keys': '1000'}
    out = []
    while True:
        x = ET.fromstring(get(base, params).content)
        out += [(base + '/' + c.findtext('{*}Key'), int(c.findtext('{*}Size'))) for c in x.findall('{*}Contents') if c.findtext('{*}Key').endswith('.dcm')]
        if x.findtext('{*}IsTruncated') != 'true': break
        params['continuation-token'] = x.findtext('{*}NextContinuationToken')
    assert len(out) == int(row.instanceCount), (row.crdc_series_uuid, len(out), row.instanceCount)
    return out


def header(item):
    url, size = item
    for n in (4096, 16384, 65536):
        b = get(url, headers={'Range': f'bytes=0-{n-1}'}).content
        try:
            ds = pydicom.dcmread(io.BytesIO(b), stop_before_pixels=True, force=True)
            return url, size, int(ds.TemporalPositionIdentifier)
        except Exception:
            continue
    raise ValueError('header unreadable ' + url)


def fetch(task):
    url, path, size = task
    if path.exists() and path.stat().st_size == size:
        data = path.read_bytes()
    else:
        data = get(url).content
        assert len(data) == size and data[128:132] == b'DICM', url
        path.parent.mkdir(parents=True, exist_ok=True); path.write_bytes(data)
    return dict(url=url, file=str(path.relative_to(R)), bytes=size, sha256=sha(data))


def select_sample():
    part = pd.read_csv(B / 'baseline_results/partition_manifest.csv')
    dev = set(part.loc[part.role.eq('development'), 'canonical_patient_key'])
    v = pd.read_csv(B / 'cohort/visits.csv')
    v = v[v.canonical_patient_key.isin(dev) & v.valid_ftv_pe & ~v.duplicate_patient_visit]
    t3 = v[v.visit.eq('T3')].set_index('canonical_patient_key').ftv_pe_ml.sort_index()
    ok = set(v[v.visit.eq('T1')].canonical_patient_key)
    t3 = t3[t3.index.isin(ok)]
    strata = {'zero': t3[t3.eq(0)].index, 'le1': t3[(t3 > 0) & (t3 <= 1)].index, 'gt1': t3[t3 > 1].index}
    rng = np.random.default_rng(SEED)
    take = {'zero': len(strata['zero']), 'le1': 45, 'gt1': 46}
    sample = []
    for s in ['zero', 'le1', 'gt1']:
        ids = sorted(strata[s])
        chosen = ids if take[s] == len(ids) else sorted(rng.choice(ids, take[s], replace=False).tolist())
        w = len(ids) / len(chosen)
        sample += [dict(canonical_patient_key=k, stratum=s, stratum_size=len(ids), weight=w) for k in chosen]
    rows = []
    for s in sample:
        for visit in ['T1', 'T3']:
            r = v[(v.canonical_patient_key == s['canonical_patient_key']) & v.visit.eq(visit)]
            assert len(r) == 1
            r = r.iloc[0]
            rows.append(s | dict(visit=visit, study_uid=r.study_uid, source_patient_id=r.source_patient_id,
                                 source_ftv_pe_ml=float(r.ftv_pe_ml), pe_threshold_percent=float(r.pe_threshold_percent)))
    assert not (set(x['canonical_patient_key'] for x in rows) - dev)
    return rows


def main():
    O.mkdir(exist_ok=True); RAW.mkdir(parents=True, exist_ok=True)
    rows = select_sample()
    freeze = dict(protocol=PROTOCOL.name, protocol_sha256=sha(PROTOCOL.read_bytes()), script_sha256=sha(Path(__file__).read_bytes()),
                  seed=SEED, patients=len(rows) // 2, visits=len(rows), reserved_read=False, pcr_read=False, sample=rows)
    p = O / 'sample_freeze.json'
    if p.exists():
        old = json.loads(p.read_text(encoding='utf-8'))
        assert old['protocol_sha256'] == freeze['protocol_sha256'] and old['sample'] == rows, 'protocol or sample changed'
    else:
        p.write_text(json.dumps(freeze, indent=2), encoding='utf-8')
    idx = pd.read_parquet(R / 'data/metadata/ispy2/idc_series.parquet')
    mpath = O / 'retrieval_manifest.json'
    manifest = json.loads(mpath.read_text(encoding='utf-8')) if mpath.exists() else {}
    total = sum(m['bytes'] for m in manifest.values() if m.get('status') == 'complete')
    t0 = time.time()
    for n, r in enumerate(rows, 1):
        key = r['canonical_patient_key'] + '|' + r['visit']
        if manifest.get(key, {}).get('status') == 'complete': continue
        rec = dict(canonical_patient_key=r['canonical_patient_key'], visit=r['visit'], study_uid=r['study_uid'])
        try:
            st = idx[idx.StudyInstanceUID.eq(r['study_uid'])]
            mrow = st[st.SeriesDescription.str.contains('Analysis Mask', case=False, na=False)]
            drow = st[st.SeriesDescription.str.contains('cropped: original DCE', case=False, na=False)]
            assert len(mrow) == 1 and len(drow) == 1, ('series count', len(mrow), len(drow))
            mrow, drow = mrow.iloc[0], drow.iloc[0]
            mobj = listing(mrow); assert len(mobj) == 1
            mask = fetch((mobj[0][0], RAW / str(mrow.crdc_series_uuid) / Path(mobj[0][0]).name, mobj[0][1]))
            ds = pydicom.dcmread(R / mask['file'], stop_before_pixels=True)
            assert str(ds.PatientID) == r['source_patient_id'] and str(ds.StudyInstanceUID) == r['study_uid']
            phases = [int(x) for x in ds[(0x117, 0x1035)].value]
            assert len(set(phases)) == 3
            objs = listing(drow)
            with ThreadPoolExecutor(max_workers=8) as pool:
                heads = list(pool.map(header, objs))
            keep = [(u, s, tp) for u, s, tp in heads if tp in phases]
            nbytes = sum(s for _, s, _ in keep)
            assert total + nbytes <= CAP, 'byte cap reached'
            folder = RAW / str(drow.crdc_series_uuid)
            with ThreadPoolExecutor(max_workers=8) as pool:
                got = list(pool.map(fetch, [(u, folder / Path(u).name, s) for u, s, _ in keep]))
            tp = {u: t for u, _, t in heads}
            for g in got:
                g['TemporalPositionIdentifier'] = tp[g['url']]
            d0 = pydicom.dcmread(R / got[0]['file'], stop_before_pixels=True)
            assert str(d0.PatientID) == r['source_patient_id'] and str(d0.StudyInstanceUID) == r['study_uid']
            assert str(d0.SeriesInstanceUID) == str(drow.SeriesInstanceUID)
            total += nbytes + mask['bytes']
            rec |= dict(status='complete', mask=mask, mask_series_uid=str(mrow.SeriesInstanceUID), dce_series_uid=str(drow.SeriesInstanceUID),
                        source_phases=phases, all_phases=sorted(set(t for _, _, t in heads)), dce_objects=got,
                        bytes=nbytes + mask['bytes'])
        except Exception as e:
            rec |= dict(status='failed', error=f'{type(e).__name__}: {e}')
        manifest[key] = rec
        mpath.write_text(json.dumps(manifest, indent=1), encoding='utf-8')
        print(json.dumps(dict(n=n, of=len(rows), key=key, status=rec['status'], GB=round(total / 1e9, 2),
                              minutes=round((time.time() - t0) / 60, 1), err=rec.get('error'))), flush=True)
    print(json.dumps(dict(done=sum(m['status'] == 'complete' for m in manifest.values()), failed=[k for k, m in manifest.items() if m['status'] != 'complete'], GB=total / 1e9)), flush=True)


if __name__ == '__main__':
    main()
