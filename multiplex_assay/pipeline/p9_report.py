from __future__ import annotations

import csv
import json
from dataclasses import asdict
from pathlib import Path

from core.state import ProjectState

PREDICTION_LABEL = "پیش‌بینی نرم‌افزاری"


def p9_report(state: ProjectState, *, output_dir: str | Path) -> ProjectState:
    """نوشتن خروجی‌های CSV و JSON بدون ذخیره توالی‌های خام ورودی (raw_fasta)."""
    out = Path(output_dir)
    out.mkdir(parents=True, exist_ok=True)

    order_path = out / "order_sheet.csv"
    warnings_path = out / "warnings_report.csv"
    report_path = out / "run_report.json"

    order_columns = [
        "tube_id",
        "target",
        "role",
        "channel",
        "sequence_5_to_3",
        "length_bp",
        "tm_c",
        "gc_pct",
        "conc_nm",
        "risk_level",
        "prediction_status",
    ]
    with order_path.open("w", encoding="utf-8-sig", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=order_columns)
        writer.writeheader()
        for tube in state.tubes:
            for item in tube.assignments:
                for role, seq_key, tm_key, gc_key in (
                    ("forward", "forward_seq", "forward_tm", "forward_gc"),
                    ("reverse", "reverse_seq", "reverse_tm", "reverse_gc"),
                    ("probe", "probe_seq", "probe_tm", "probe_gc"),
                ):
                    seq = item[seq_key]
                    if not seq:
                        continue
                    writer.writerow(
                        {
                            "tube_id": tube.tube_id,
                            "target": item["target"],
                            "role": role,
                            "channel": item["channel"],
                            "sequence_5_to_3": seq,
                            "length_bp": len(seq),
                            "tm_c": item[tm_key],
                            "gc_pct": item[gc_key],
                            "conc_nm": 250 if role == "probe" else 400,
                            "risk_level": item["risk_level"],
                            "prediction_status": PREDICTION_LABEL,
                        }
                    )
            ctrl = tube.internal_control
            writer.writerow(
                {
                    "tube_id": tube.tube_id,
                    "target": ctrl["target"],
                    "role": ctrl["role"],
                    "channel": ctrl["channel"],
                    "sequence_5_to_3": ctrl["sequence_5_to_3"],
                    "length_bp": ctrl["length_bp"],
                    "tm_c": ctrl["tm_c"],
                    "gc_pct": ctrl["gc_pct"],
                    "conc_nm": ctrl["conc_nm"],
                    "risk_level": ctrl["risk_level"],
                    "prediction_status": PREDICTION_LABEL,
                }
            )

    with warnings_path.open("w", encoding="utf-8-sig", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=["stage", "code", "is_relaxation", "message", "details"])
        writer.writeheader()
        for w in state.warnings:
            writer.writerow(
                {
                    "stage": w.stage,
                    "code": w.code,
                    "is_relaxation": w.is_relaxation,
                    "message": w.message,
                    "details": json.dumps(w.details, ensure_ascii=False),
                }
            )

    state.completed_stages.append("P9")
    payload = {
        "run_id": state.run_id,
        "panel_name": state.request.panel_name,
        "assay_type": state.request.assay_type.value,
        "targets": state.normalized_targets,
        "prediction_status": PREDICTION_LABEL,
        "completed_stages": state.completed_stages,
        "p5_attempt": state.p5_attempt,
        "p5_relax_factor": state.p5_relax_factor,
        "relaxation_count": state.relaxation_count,
        "warnings": [asdict(w) for w in state.warnings],
        "assay": [asdict(t) for t in state.tubes],
    }
    report_path.write_text(json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8")

    state.reports = {
        "order_sheet_csv": str(order_path),
        "warnings_report_csv": str(warnings_path),
        "run_report_json": str(report_path),
    }
    return state
