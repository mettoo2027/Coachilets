"""Command-line runner for the generic multiplex assay pipeline (P1-P9)."""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent / "multiplex_assay"))

from core.state import AssayType, Request
from runner import run_project


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Run the multiplex assay pipeline P1-P9 on a FASTA input."
    )
    parser.add_argument("--targets", required=True, help="Comma-separated target names.")
    parser.add_argument("--fasta", required=True, help="Path to the input FASTA file.")
    parser.add_argument(
        "--assay",
        default="qpcr_taqman",
        choices=[a.value for a in AssayType],
        help="Assay type (default: qpcr_taqman).",
    )
    parser.add_argument("--output", default="outputs", help="Output root directory.")
    parser.add_argument("--cache", default="cache", help="Offline disk cache directory.")
    parser.add_argument("--tube-capacity", type=int, default=3, help="Maximum targets per tube.")
    parser.add_argument("--max-p5-retries", type=int, default=2, help="Maximum P5 relaxation retries.")
    parser.add_argument("--channels", default="FAM,HEX,ROX,CY5", help="Comma-separated qPCR channels.")
    parser.add_argument("--internal-control-channel", default="CY5", help="Internal control qPCR channel.")
    args = parser.parse_args()

    targets = [t.strip() for t in args.targets.split(",") if t.strip()]
    channels = [c.strip() for c in args.channels.split(",") if c.strip()]
    raw_fasta = Path(args.fasta).read_text(encoding="utf-8")
    request = Request(
        assay_type=AssayType(args.assay),
        targets=targets,
        raw_fasta=raw_fasta,
        tube_capacity=args.tube_capacity,
        max_p5_retries=args.max_p5_retries,
        channels=channels,
        internal_control_channel=args.internal_control_channel,
    )
    state = run_project(request, cache_dir=args.cache, output_root=args.output)

    print(f"run_id: {state.run_id}")
    print(f"completed stages: {', '.join(state.completed_stages)}")
    print(f"warnings: {len(state.warnings)}")
    for name, path in state.reports.items():
        print(f"{name}: {path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
