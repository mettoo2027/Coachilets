from __future__ import annotations

import math
from collections import Counter

from core.state import AlignmentResult, ProjectState


def _shannon_entropy(bases: list[str]) -> float:
    valid = [b for b in bases if b in "ACGT"]
    if not valid:
        return 0.0
    counts = Counter(valid)
    total = len(valid)
    return round(-sum((c / total) * math.log2(c / total) for c in counts.values()), 4)


def p3_align(state: ProjectState, *, aligner_name: str = "builtin_gapless") -> ProjectState:
    """ایجاد توالی اجماع و امتیاز حفاظت/آنتروپی برای هر هدف."""
    for target in state.normalized_targets:
        records = state.sequences.get(target, [])
        if not records:
            continue

        min_len = min(len(r.sequence) for r in records)
        aligned = [(r.record_id, r.sequence[:min_len]) for r in records]
        consensus_chars: list[str] = []
        conservation: list[float] = []
        entropy: list[float] = []

        for pos in range(min_len):
            col = [seq[pos] for _, seq in aligned]
            counts = Counter(b for b in col if b in "ACGT")
            if not counts:
                consensus_chars.append("N")
                conservation.append(0.0)
                entropy.append(0.0)
            else:
                top_base, top_count = counts.most_common(1)[0]
                consensus_chars.append(top_base)
                conservation.append(round(top_count / len(col), 4))
                entropy.append(_shannon_entropy(col))

        state.alignments[target] = AlignmentResult(
            target=target,
            aligned_records=aligned,
            consensus="".join(consensus_chars),
            conservation_scores=conservation,
            entropy_bits=entropy,
            aligner_name=aligner_name,
        )

    state.completed_stages.append("P3")
    return state
