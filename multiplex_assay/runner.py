from __future__ import annotations

import uuid
from pathlib import Path

from core.cache import DiskCache
from core.state import ProjectState, Request
from pipeline.p1_validate import p1_validate
from pipeline.p2_fetch import p2_fetch
from pipeline.p3_align import p3_align
from pipeline.p4_regions import p4_regions
from pipeline.p5_candidates import p5_candidates
from pipeline.p6_specificity import HostScreener, p6_specificity
from pipeline.p7_optimize import p7_optimize
from pipeline.p8_assemble import p8_assemble
from pipeline.p9_report import p9_report


def run_project(
    request: Request,
    *,
    cache_dir: str | Path = "cache",
    output_root: str | Path = "outputs",
    host_screener: HostScreener | None = None,
    relax_step: float = 0.25,
    max_relax_factor: float = 2.0,
) -> ProjectState:
    """اجرای کامل P1 تا P9 با بازگشت مشروط P7 -> P5 در سقف max_p5_retries."""
    run_id = uuid.uuid4().hex[:12]
    state = ProjectState(request=request, run_id=run_id)
    cache = DiskCache(cache_dir)

    state = p1_validate(state)
    state = p2_fetch(state, cache=cache)
    state = p3_align(state)
    state = p4_regions(state)

    max_attempts = 1 + (request.max_p5_retries if request.allow_relaxation else 0)
    relax_factor = 1.0

    for attempt in range(1, max_attempts + 1):
        state.p5_attempt = attempt
        state.p5_relax_factor = round(relax_factor, 3)

        state = p5_candidates(state, relax_factor=state.p5_relax_factor)
        state.completed_stages[-1] = f"P5@attempt{attempt}"

        state = p6_specificity(state, host_screener=host_screener)
        state.completed_stages[-1] = f"P6@attempt{attempt}"

        state = p7_optimize(state)
        state.completed_stages[-1] = f"P7@attempt{attempt}"

        has_acceptable = bool(state.best_sets) and state.best_sets[0].tm_spread_c <= 5.0
        if has_acceptable:
            break

        if attempt < max_attempts:
            next_relax = min(max_relax_factor, round(relax_factor + relax_step, 3))
            state.add_warning(
                "P7",
                "RETRY_WITH_RELAXATION",
                f"تلاش {attempt} خروجی قابل‌قبول نداد؛ بازگشت به P5 با relax_factor={next_relax}.",
                is_relaxation=True,
                details={"attempt": attempt, "next_relax_factor": next_relax},
            )
            relax_factor = next_relax
        else:
            state.add_warning(
                "P7",
                "RETRY_BUDGET_EXHAUSTED",
                "بودجه تلاش مجدد P5-P7 به پایان رسید؛ بهترین نتیجه موجود ارسال می‌شود.",
                is_relaxation=True,
                details={"total_attempts": attempt, "final_relax_factor": state.p5_relax_factor},
            )

    if not state.best_sets:
        raise RuntimeError("No multiplex set could be built for all targets.")

    state = p8_assemble(state)
    state = p9_report(state, output_dir=Path(output_root) / run_id)
    return state
