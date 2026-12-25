from __future__ import annotations

import csv
import json
import sys
from pathlib import Path


def fail(message: str) -> int:
    print(message, file=sys.stderr)
    return 1


def main() -> int:
    if len(sys.argv) not in (2, 3):
        print("usage: python scripts/validate_outputs.py RUN_DIR [ASSAY_TYPE]", file=sys.stderr)
        return 2

    expected_assay = sys.argv[2] if len(sys.argv) == 3 else None
    run_dir = Path(sys.argv[1])
    report_path = run_dir / "run_report.json"
    order_path = run_dir / "order_sheet.csv"
    warnings_path = run_dir / "warnings_report.csv"

    for path in (report_path, order_path, warnings_path):
        if not path.is_file():
            return fail(f"missing: {path}")

    report = json.loads(report_path.read_text(encoding="utf-8"))
    required_keys = {"run_id", "completed_stages", "targets", "assay", "assay_type"}
    missing_keys = required_keys - report.keys()
    if missing_keys:
        return fail(f"missing report keys: {sorted(missing_keys)}")
    if expected_assay is not None and report["assay_type"] != expected_assay:
        return fail(f"expected assay_type {expected_assay}, got {report['assay_type']}")
    if report["run_id"] != run_dir.name:
        return fail("run_id does not match output directory")
    if not report["targets"] or not report["assay"]:
        return fail("targets and assay must not be empty")
    assigned_targets = {
        assignment["target"]
        for tube in report["assay"]
        for assignment in tube["assignments"]
    }
    if set(report["targets"]) != assigned_targets:
        return fail("assigned targets do not match requested targets")

    stages = report["completed_stages"]
    required_stages = {"P1", "P2", "P3", "P4", "P8", "P9"}
    if not required_stages.issubset(stages):
        return fail("not all pipeline stages completed")
    for stage in ("P5", "P6", "P7"):
        if not any(item.startswith(stage) for item in stages):
            return fail(f"missing stage: {stage}")

    with order_path.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle)
        required_columns = {"tube_id", "target", "role", "channel", "sequence_5_to_3"}
        missing_columns = required_columns - set(reader.fieldnames or [])
        if missing_columns:
            return fail(f"missing order_sheet columns: {sorted(missing_columns)}")
        if not list(reader):
            return fail("order_sheet.csv has no data rows")

    with warnings_path.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle)
        required_columns = {"stage", "code", "message"}
        missing_columns = required_columns - set(reader.fieldnames or [])
        if missing_columns:
            return fail(f"missing warnings_report columns: {sorted(missing_columns)}")

    print(f"validated outputs: {run_dir}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
