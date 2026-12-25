from __future__ import annotations

import itertools

from core.state import MultiplexSet, ProjectState


def p7_optimize(
    state: ProjectState,
    *,
    per_target_pool: int = 3,
    top_sets: int = 5,
    max_combinations: int = 1500,
) -> ProjectState:
    """یافتن بهترین ترکیب چندتایی بر پایه پراکندگی Tm و امتیاز جفت‌ها."""
    targets = state.normalized_targets
    if not targets or not all(state.candidates.get(t) for t in targets):
        state.best_sets = []
        state.completed_stages.append("P7")
        return state

    pools = [state.candidates[t][:per_target_pool] for t in targets]
    ranked: list[MultiplexSet] = []

    for idx, combo in enumerate(itertools.product(*pools)):
        if idx >= max_combinations:
            break
        sets_by_target = {t: cset for t, cset in zip(targets, combo)}
        tms = [cset.forward.tm_c for cset in combo] + [cset.reverse.tm_c for cset in combo]
        tm_spread = round(max(tms) - min(tms), 2)
        mean_pair = sum(cset.pair_score for cset in combo) / len(combo)
        high_risk_penalty = 0.25 * sum(1 for cset in combo if cset.risk_level == "HIGH")
        total_score = round(max(0.0, mean_pair - (tm_spread / 20.0) - high_risk_penalty), 3)

        ranked.append(
            MultiplexSet(
                targets=targets,
                sets_by_target=sets_by_target,
                tm_spread_c=tm_spread,
                cross_dimer_penalty=0.0,
                amplicon_spacing_score=1.0,
                total_score=total_score,
            )
        )

    ranked.sort(key=lambda x: x.total_score, reverse=True)
    state.best_sets = ranked[:top_sets]
    state.completed_stages.append("P7")
    return state
