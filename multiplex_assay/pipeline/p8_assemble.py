from __future__ import annotations

from core.state import ProjectState, TubeAssignment

def p8_assemble(state: ProjectState) -> ProjectState:
    """تقسیم اهداف منتخب به لوله‌های واکنش همراه با کنترل داخلی."""
    cap = max(1, state.request.tube_capacity)
    channels = state.request.channels or ["FAM", "HEX", "ROX", "CY5"]
    ctrl_id = state.request.internal_control_id
    best = state.best_sets[0] if state.best_sets else None

    tubes: list[TubeAssignment] = []
    target_list = best.targets if best else state.normalized_targets

    for chunk_idx in range(0, len(target_list), cap):
        chunk = target_list[chunk_idx : chunk_idx + cap]
        tube_id = f"TUBE_{(chunk_idx // cap) + 1:02d}"
        assignments: list[dict] = []

        for ch_idx, tgt in enumerate(chunk):
            cset = best.sets_by_target.get(tgt) if best else None
            assignments.append(
                {
                    "target": tgt,
                    "channel": channels[ch_idx % len(channels)],
                    "forward_seq": cset.forward.sequence if cset else "",
                    "forward_tm": cset.forward.tm_c if cset else 0.0,
                    "forward_gc": cset.forward.gc_pct if cset else 0.0,
                    "reverse_seq": cset.reverse.sequence if cset else "",
                    "reverse_tm": cset.reverse.tm_c if cset else 0.0,
                    "reverse_gc": cset.reverse.gc_pct if cset else 0.0,
                    "probe_seq": cset.probe.sequence if (cset and cset.probe) else "",
                    "probe_tm": cset.probe.tm_c if (cset and cset.probe) else 0.0,
                    "probe_gc": cset.probe.gc_pct if (cset and cset.probe) else 0.0,
                    "risk_level": cset.risk_level if cset else "UNRESOLVED",
                }
            )

        tubes.append(
            TubeAssignment(
                tube_id=tube_id,
                assignments=assignments,
                internal_control={
                    "target": ctrl_id,
                    "role": "internal_control",
                    "channel": state.request.internal_control_channel,
                    "sequence_5_to_3": "CONTROL_PRIMER_PLACEHOLDER",
                    "length_bp": 26,
                    "tm_c": 60.0,
                    "gc_pct": 50.0,
                    "conc_nm": 200,
                    "risk_level": "CONTROL",
                },
                recommended_protocol={
                    "disclaimer": "پیش‌بینی نرم‌افزاری — نیازمند تأیید آزمایشگاهی (wet-lab).",
                    "annealing_c": 60.0,
                    "cycles": 40,
                },
            )
        )

    state.tubes = tubes
    state.completed_stages.append("P8")
    return state
