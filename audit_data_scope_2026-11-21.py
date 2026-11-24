"""Read-only scope audit of the I-SPY2 longitudinal FTV cohort.

Purpose: widen the verification surface for the TBME manuscript without touching
any frozen experiment, model output, reserved-center result, or clinical table.
This script only reads cohort CSVs and writes a dated audit report + JSON.

It quantifies facts already implied by the cohort tables but not previously
reported as a single audit: visit completeness, PE-threshold consistency,
manufacturer/field-strength coverage, voxel-volume residual, center sizes, and
reserved-center composition. These are measurement-definition facts, not
performance claims.
"""
from __future__ import annotations

import csv
import hashlib
import json
import statistics
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parent  # .../experiments/tbme_twin_feasibility
COHORT = ROOT / "cohort"
BASELINE = ROOT / "baseline_results"
OUTDIR = ROOT / "data_scope_audit_2026-11-21"
OUTDIR.mkdir(exist_ok=True)

VISITS = COHORT / "visits.csv"
PATIENTS = COHORT / "patients.csv"
PARTITION = BASELINE / "partition_manifest.csv"


def read_csv(path: Path) -> list[dict]:
    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        return list(csv.DictReader(fh))


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def to_float(value: str) -> float | None:
    try:
        return float(value)
    except (TypeError, ValueError):
        return None


def fmt_dist(counter: Counter) -> dict:
    total = sum(counter.values())
    return {
        str(k): {"n": int(v), "pct": round(100.0 * v / total, 2) if total else None}
        for k, v in sorted(counter.items(), key=lambda kv: (-kv[1], str(kv[0])))
    }


def main() -> None:
    visits = read_csv(VISITS)
    patients = read_csv(PATIENTS)
    partition = read_csv(PARTITION)
    role_by_patient = {r["canonical_patient_key"]: r["role"] for r in partition}

    # --- cohort structure -------------------------------------------------
    by_patient: dict[str, dict] = defaultdict(dict)
    visit_rows = Counter()
    dup_patient_visit = 0
    unlinked_rows = 0
    for row in visits:
        key = row["canonical_patient_key"]
        visit = row["visit"]
        if not key:
            # Header-only ACRIN rows not linked to the 985-patient clinical cohort.
            unlinked_rows += 1
            continue
        visit_rows[visit] += 1
        if visit in by_patient[key]:
            dup_patient_visit += 1
        by_patient[key][visit] = row

    keys = sorted(by_patient)
    cores = ("T0", "T1", "T3")
    complete_core = sum(1 for k in keys if all(v in by_patient[k] for v in cores))
    partial_core = len(keys) - complete_core

    # --- threshold consistency across the three core visits --------------
    thr_profile = Counter()
    thr_any = Counter()
    thr_changed = []
    for k in keys:
        vals = [to_float(by_patient[k][v]["pe_threshold_percent"]) for v in cores if v in by_patient[k]]
        present = [v for v in vals if v is not None]
        if len(present) == 3:
            profile = tuple(sorted(set(present)))
            thr_profile[str(profile)] += 1
            if len(profile) > 1:
                thr_changed.append(k)
        for v in present:
            thr_any[v] += 1

    # --- acquisition coverage (measurement-definition facts) -------------
    manufacturer = Counter()
    field_strength = Counter()
    mf_by_visit = Counter()
    mf_by_role = Counter()
    site_patients = defaultdict(set)
    roles = Counter()
    for k in keys:
        role = role_by_patient.get(k, "not_in_partition")
        roles[role] += 1
        for v, row in by_patient[k].items():
            mf = (row.get("manufacturer") or "").strip() or "MISSING"
            fs = (row.get("field_strength_t") or "").strip() or "MISSING"
            manufacturer[mf] += 1
            field_strength[fs] += 1
            if v in cores:
                mf_by_visit[(v, mf)] += 1
            mf_by_role[(role, mf)] += 1
            site = (row.get("site_id") or "").strip() or "MISSING"
            site_patients[site].add(k)

    site_sizes = Counter({s: len(p) for s, p in site_patients.items()})

    # --- FTV value / voxel-count consistency -----------------------------
    residuals = []
    n_valid = 0
    n_zero = 0
    n_missing_ftv = 0
    for k in keys:
        for v, row in by_patient[k].items():
            f = to_float(row.get("ftv_pe_ml"))
            if f is None:
                n_missing_ftv += 1
                continue
            if f == 0.0:
                n_zero += 1
            r = to_float(row.get("max_voxel_volume_residual_ml"))
            if r is not None:
                residuals.append(abs(r))
            if (row.get("valid_ftv_pe") or "").strip().lower() == "true":
                n_valid += 1

    absres = sorted(residuals)
    residual_stats = {
        "n": len(absres),
        "max_abs_ml": absres[-1] if absres else None,
        "median_abs_ml": statistics.median(absres) if absres else None,
        "n_above_1e-6_ml": sum(1 for r in absres if r > 1e-6),
        "n_above_1e-9_ml": sum(1 for r in absres if r > 1e-9),
    }

    # --- reserved-center composition -------------------------------------
    reserved_keys = [k for k, r in role_by_patient.items() if r == "confirmation_reserved_not_scored"]
    reserved_sites = Counter()
    reserved_mf = Counter()
    for k in reserved_keys:
        t0 = by_patient.get(k, {}).get("T0")
        if t0:
            reserved_sites[(t0.get("site_id") or "").strip()] += 1
            reserved_mf[(t0.get("manufacturer") or "").strip()] += 1

    report = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "purpose": "Read-only measurement-scope audit; no model fit, no reserved outcome read, no frozen output modified.",
        "inputs": {str(p.relative_to(ROOT.parent.parent)): sha256(p) for p in (VISITS, PATIENTS, PARTITION)},
        "structure": {
            "visit_rows": len(visits),
            "unique_patients_in_cohort": len(keys),
            "patient_rows_in_patients_csv": len(patients),
            "header_only_rows_excluded_no_patient_key": unlinked_rows,
            "visit_counts_by_label": fmt_dist(visit_rows),
            "duplicate_patient_visit_keys": dup_patient_visit,
            "patients_complete_T0_T1_T3": complete_core,
            "patients_partial_core": partial_core,
        },
        "pe_threshold": {
            "core_visit_threshold_counts_pct": fmt_dist(thr_any),
            "patients_by_cross_visit_threshold_profile": fmt_dist(thr_profile),
            "patients_with_threshold_change_across_core_visits": len(thr_changed),
        },
        "acquisition": {
            "manufacturer_by_core_visit": fmt_dist(manufacturer),
            "field_strength_by_core_visit": fmt_dist(field_strength),
            "manufacturer_by_visit_label": {f"{v}|{m}": n for (v, m), n in sorted(mf_by_visit.items())},
            "manufacturer_by_partition_role": {f"{r}|{m}": n for (r, m), n in sorted(mf_by_role.items())},
            "site_count": len(site_patients),
            "site_patient_size_distribution": fmt_dist(site_sizes),
        },
        "ftv_value_consistency": {
            "visits_with_valid_ftv_pe": n_valid,
            "visits_with_zero_ftv_pe": n_zero,
            "visits_missing_ftv_pe": n_missing_ftv,
            "voxel_volume_residual": residual_stats,
            "note": "max_voxel_volume_residual_ml is the stored residual between published FTV_PE and voxel-count x voxel-volume; it is a source-table integrity fact, not a re-segmentation.",
        },
        "partition": {
            "role_counts": fmt_dist(roles),
            "reserved_patients": len(reserved_keys),
            "reserved_site_sizes": fmt_dist(reserved_sites),
            "reserved_manufacturer": fmt_dist(reserved_mf),
        },
        "interpretation_limits": [
            "Cohort-membership and source-table facts only; no new performance estimate and no reserved-center scoring.",
            "Manufacturer/field-strength are acquisition metadata; they do not establish scanner-protocol harmonisation.",
            "Residual field reflects stored voxel-volume arithmetic agreement, not pixel-level mask re-derivation.",
            "Reserved patients were not read for outcome or scored here; their composition is reported from the frozen manifest only.",
        ],
    }

    (OUTDIR / "scope_audit.json").write_text(
        json.dumps(report, indent=2, ensure_ascii=False), encoding="utf-8"
    )

    s = report["structure"]
    thr = report["pe_threshold"]
    acq = report["acquisition"]
    ftv = report["ftv_value_consistency"]
    part = report["partition"]
    lines = [
        "# 数据核实范围扩展审计（只读）",
        "",
        f"生成时间：{report['generated_utc']}。",
        "",
        "本审计只读 `cohort/` 与冻结分区清单，统计此前未单独报告的**测量定义事实**；",
        "不重训模型、不读取预留结局、不改动任何冻结输出。它不构成性能结论。",
        "",
        "## 1. 队列结构",
        "",
        "| 项目 | 值 |",
        "|---|---:|",
        f"| 访视表行数 | {s['visit_rows']} |",
        f"| 唯一患者 | {s['unique_patients_in_cohort']} |",
        f"| 患者表行数 | {s['patient_rows_in_patients_csv']} |",
        f"| 无患者键的头记录行（已排除） | {s['header_only_rows_excluded_no_patient_key']} |",
        f"| T0/T1/T3 三次齐全的患者 | {s['patients_complete_T0_T1_T3']} |",
        f"| 核心访视不全的患者 | {s['patients_partial_core']} |",
        f"| 重复 患者×访视 键 | {s['duplicate_patient_visit_keys']} |",
        "",
        "访视标签分布：" + "；".join(f"{k} {v['n']}" for k, v in s["visit_counts_by_label"].items()) + "。",
        "",
        "## 2. PE 阈值跨访视一致性",
        "",
        "| 项目 | 值 |",
        "|---|---:|",
        f"| 三次核心访视阈值一致的患者 | {len(keys) - thr['patients_with_threshold_change_across_core_visits']} |",
        f"| 三次核心访视阈值不一致的患者 | {thr['patients_with_threshold_change_across_core_visits']} |",
        "",
        "核心访视阈值分布：" + "；".join(
            f"{k}% {v['n']} 次（{v['pct']}%）" for k, v in thr["core_visit_threshold_counts_pct"].items()
        ) + "。",
        "",
        "## 3. 采集覆盖（跨中心/厂商的算子适用性证据）",
        "",
        f"匿名中心数：{acq['site_count']}。按中心的患者数分布见 `scope_audit.json`。",
        "",
        "厂商（核心访视）：" + "；".join(
            f"{k} {v['n']}（{v['pct']}%）" for k, v in acq["manufacturer_by_core_visit"].items()
        ) + "。",
        "",
        "场强（核心访视）：" + "；".join(
            f"{k} T {v['n']}（{v['pct']}%）" for k, v in acq["field_strength_by_core_visit"].items()
        ) + "。",
        "",
        "## 4. FTV 值与体素计数一致性",
        "",
        "| 项目 | 值 |",
        "|---|---:|",
        f"| valid_ftv_pe 为真的访视 | {ftv['visits_with_valid_ftv_pe']} |",
        f"| FTV_PE 为零的访视 | {ftv['visits_with_zero_ftv_pe']} |",
        f"| 缺失 FTV_PE 的访视 | {ftv['visits_missing_ftv_pe']} |",
        f"| 体素残差样本数 | {ftv['voxel_volume_residual']['n']} |",
        f"| 残差绝对值中位数 (mL) | {ftv['voxel_volume_residual']['median_abs_ml']} |",
        f"| 残差绝对值最大值 (mL) | {ftv['voxel_volume_residual']['max_abs_ml']} |",
        f"| 残差 > 1e-6 mL 的访视 | {ftv['voxel_volume_residual']['n_above_1e-6_ml']} |",
        "",
        "## 5. 分区与预留中心构成",
        "",
        "分区角色：" + "；".join(f"{k} {v['n']}" for k, v in part["role_counts"].items()) + "。",
        "",
        f"预留患者 {part['reserved_patients']} 人；中心构成：" + "；".join(
            f"{k} {v['n']}" for k, v in part["reserved_site_sizes"].items()
        ) + "；厂商构成：" + "；".join(
            f"{k} {v['n']}" for k, v in part["reserved_manufacturer"].items()
        ) + "。",
        "",
        "## 6. 解释边界",
        "",
    ]
    lines.extend(f"- {x}" for x in report["interpretation_limits"])
    (OUTDIR / "SCOPE_AUDIT_2026-11-21.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(json.dumps(report, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
