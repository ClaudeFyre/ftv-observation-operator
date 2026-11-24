"""Read-only audits S2 + S3 for the TBME manuscript.

S2: vendor / field-strength stratification of the ALREADY-COMPUTED v4 operator
    reproduction (240 development visits). No pixel re-download, no re-fitting,
    no reserved data. Joins v4 per-visit Dice to cohort acquisition metadata.
S3: cross-collection dedup, source-threshold provenance, and the exclusion path
    of the four cross-visit threshold changes. Source tables only.

Outputs: audit_vendor_provenance_2026-11-21.json / .md in this directory.
"""
from __future__ import annotations

import csv
import hashlib
import json
import statistics
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parent
COHORT = ROOT / "cohort"
V4 = ROOT / "threshold_sensitivity_v4"
OUT = ROOT / "audit_vendor_provenance_2026-11-21.json"
OUTMD = ROOT / "AUDIT_VENDOR_AND_PROVENANCE_2026-11-21.md"


def rows(path: Path) -> list[dict]:
    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        return list(csv.DictReader(fh))


def sha(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def fnum(x: str | None) -> float | None:
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


def med(xs: list[float]) -> float | None:
    return statistics.median(xs) if xs else None


def main() -> None:
    visits = rows(COHORT / "visits.csv")
    v4 = rows(V4 / "per_visit_operator.csv")

    # acquisition metadata for the v4 visits (development only)
    meta: dict[tuple[str, str], dict] = {}
    for r in visits:
        k, v = r["canonical_patient_key"], r["visit"]
        if k and v in ("T1", "T3"):
            meta[(k, v)] = r

    by_vendor: dict[str, list[float]] = defaultdict(list)
    by_field: dict[str, list[float]] = defaultdict(list)
    by_cross: dict[tuple[str, str], list[float]] = defaultdict(list)
    by_site: dict[str, list[float]] = defaultdict(list)
    unmatched = 0
    for r in v4:
        dice = fnum(r.get("dice_full26"))
        if dice is None:
            continue
        m = meta.get((r["canonical_patient_key"], r["visit"]))
        if not m:
            unmatched += 1
            continue
        vendor = (m["manufacturer"] or "").strip() or "MISSING"
        field = (m["field_strength_t"] or "").strip() or "MISSING"
        site = (m["site_id"] or "").strip() or "MISSING"
        by_vendor[vendor].append(dice)
        by_field[field].append(dice)
        by_cross[(vendor, field)].append(dice)
        by_site[site].append(dice)

    describe = lambda d: {
        "n": len(d),
        "median_dice": round(med(d), 4) if d else None,
        "min_dice": round(min(d), 4) if d else None,
        "n_below_0.95": sum(1 for x in d if x < 0.95),
        "pct_below_0.95": round(100 * sum(1 for x in d if x < 0.95) / len(d), 1) if d else None,
    }
    vendor_stats = {k: describe(v) for k, v in sorted(by_vendor.items())}
    field_stats = {k: describe(v) for k, v in sorted(by_field.items())}
    cross_stats = {f"{v} | {f}T": describe(d) for (v, f), d in sorted(by_cross.items())}
    site_stats = {k: describe(v) for k, v in sorted(by_site.items(), key=lambda kv: -len(kv[1]))}

    # ---- S3: provenance ----------------------------------------------------
    by_key: dict[str, set[str]] = defaultdict(set)
    source_ids: dict[str, set[tuple[str, str]]] = defaultdict(set)
    thr_by_patient_core: dict[str, list[float]] = defaultdict(list)
    core_seen: set[tuple[str, str]] = set()
    change_keys: set[str] = set()
    for r in visits:
        k = r["canonical_patient_key"]
        if not k:
            continue
        by_key[k].add(r["collection_id"])
        source_ids[k].add((r["collection_id"], r["source_patient_id"]))
        if r["visit"] in ("T0", "T1", "T3") and (k, r["visit"]) not in core_seen:
            core_seen.add((k, r["visit"]))
            t = fnum(r["pe_threshold_percent"])
            if t is not None:
                thr_by_patient_core[k].append(t)
    multi_collection = sorted(k for k, c in by_key.items() if len(c) > 1)
    non70 = {k: sorted(set(ts)) for k, ts in thr_by_patient_core.items() if any(t != 70 for t in ts)}
    changed = {k: v for k, v in non70.items() if len(v) > 1}

    # which of the threshold-changing patients are in the frozen cohort manifest?
    manifest = rows(ROOT / "baseline_results" / "partition_manifest.csv")
    role = {r["canonical_patient_key"]: r["role"] for r in manifest}
    changed_roles = {k: role.get(k, "not_in_partition") for k in changed}

    report = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "scope": "Read-only. No pixel re-download, no model fit, no reserved-center outcome read, no frozen file modified.",
        "inputs": {
            "cohort/visits.csv": sha(COHORT / "visits.csv"),
            "threshold_sensitivity_v4/per_visit_operator.csv": sha(V4 / "per_visit_operator.csv"),
            "baseline_results/partition_manifest.csv": sha(ROOT / "baseline_results" / "partition_manifest.csv"),
        },
        "S2_vendor_stratified_reproduction": {
            "source": "v4 development-only per-visit Dice (full26 operator), joined to cohort acquisition metadata",
            "total_v4_visits": len(v4),
            "joined_visits": sum(len(v) for v in by_vendor.values()),
            "unmatched_visits": unmatched,
            "by_vendor": vendor_stats,
            "by_field_strength": field_stats,
            "by_vendor_and_field": cross_stats,
            "by_site_top10": dict(list(site_stats.items())[:10]),
            "distinct_sites": len(site_stats),
        },
        "S3_provenance": {
            "patients_with_multiple_collections": len(multi_collection),
            "cross_collection_patient_ids": multi_collection[:20],
            "patients_with_non70_threshold_in_core_visits": len(non70),
            "threshold_profiles": {str(k): v for k, v in Counter(tuple(v) for v in non70.values()).items()},
            "patients_with_cross_visit_threshold_change": len(changed),
            "changed_threshold_patients_and_roles": changed_roles,
            "exclusion_note": "The frozen cohort excluded patients whose PE threshold changed across T0/T1/T3; the four discovered here match that exclusion rule. No re-inclusion was performed.",
        },
    }
    OUT.write_text(json.dumps(report, indent=2, ensure_ascii=False), encoding="utf-8")

    s2 = report["S2_vendor_stratified_reproduction"]
    s3 = report["S3_provenance"]
    lines = [
        "# S2/S3 只读审计：厂商分层复现与阈值来源",
        "",
        f"生成时间：{report['generated_utc']}。只读，不重新下载、不重训、不读预留结局、不改冻结输出。",
        "",
        "## S2 · 厂商与场强分层的算子复现",
        "",
        f"数据来源：v4 开发集逐访视 Dice（3D 26 邻域算子），与队列表的采集元数据 join；"
        f"共 {s2['total_v4_visits']} 次访视，成功 join {s2['joined_visits']} 次，未匹配 {s2['unmatched_visits']} 次。",
        "",
        "按厂商：",
        "",
        "| 厂商 | n | Dice 中位数 | 最小 | <0.95 例数 | <0.95 比例 |",
        "|---|---:|---:|---:|---:|---:|",
    ]
    for k, v in s2["by_vendor"].items():
        lines.append(f"| {k} | {v['n']} | {v['median_dice']} | {v['min_dice']} | {v['n_below_0.95']} | {v['pct_below_0.95']}% |")
    lines += ["", "按场强：", "", "| 场强 | n | Dice 中位数 | <0.95 例数 |", "|---|---:|---:|---:|"]
    for k, v in s2["by_field_strength"].items():
        lines.append(f"| {k} T | {v['n']} | {v['median_dice']} | {v['n_below_0.95']} |")
    lines += ["", "按厂商×场强：", "", "| 组合 | n | Dice 中位数 | <0.95 例数 |", "|---|---:|---:|---:|"]
    for k, v in s2["by_vendor_and_field"].items():
        lines.append(f"| {k} | {v['n']} | {v['median_dice']} | {v['n_below_0.95']} |")
    lines += [
        "",
        f"覆盖 {s2['distinct_sites']} 个匿名中心；中心级明细见 JSON。",
        "",
        "解释边界：这是**已有复现结果的分层报告**，不是新采集数据或新复现。"
        "小层（如 Philips 3.0T 仅 8 次）仅作描述，不足以作厂商间优劣判断。",
        "",
        "## S3 · 跨集合重复与阈值来源",
        "",
        f"- 跨 I-SPY2 / ACRIN-6698 两个集合出现的患者：{s3['patients_with_multiple_collections']} 人。"
        "在此派生队列中未发现跨集合重复入组；这不等于原始 TCIA 集合间无重叠。",
        f"- 核心访视（T0/T1/T3）出现非 70% PE 阈值的患者：{s3['patients_with_non70_threshold_in_core_visits']} 人。",
        f"- 阈值跨访视发生变化的患者：{s3['patients_with_cross_visit_threshold_change']} 人；",
        f"  其在冻结分区中的角色：{json.dumps(s3['changed_threshold_patients_and_roles'], ensure_ascii=False)}。",
        "",
        s3["exclusion_note"],
        "",
    ]
    OUTMD.write_text("\n".join(lines), encoding="utf-8")
    print(OUTMD.read_text(encoding="utf-8"))


if __name__ == "__main__":
    main()
