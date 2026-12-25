from __future__ import annotations

from core.state import ProjectState


def p1_validate(state: ProjectState) -> ProjectState:
    """اعتبارسنجی درخواست و نرمال‌سازی فهرست اهداف."""
    req = state.request
    normalized: list[str] = []
    seen: set[str] = set()

    for raw_target in req.targets:
        clean = raw_target.strip().upper().replace(" ", "_")
        if not clean:
            continue
        if clean not in seen:
            seen.add(clean)
            normalized.append(clean)

    if not normalized:
        raise ValueError("حداقل یک هدف معتبر باید در Request.targets مشخص شود.")

    if req.max_p5_retries < 0:
        raise ValueError("max_p5_retries نمی‌تواند منفی باشد.")

    if not (0.0 <= req.max_n_fraction <= 1.0):
        raise ValueError("max_n_fraction باید بین 0.0 و 1.0 باشد.")

    state.normalized_targets = normalized
    state.completed_stages.append("P1")
    return state
