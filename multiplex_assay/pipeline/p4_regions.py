from __future__ import annotations

from core.state import ConservedRegion, ProjectState


def p4_regions(
    state: ProjectState,
    *,
    min_region_len: int = 80,
    min_conservation: float = 0.85,
) -> ProjectState:
    """استخراج نواحی حفاظت‌شده بر اساس امتیاز حفاظت و آنتروپی."""
    for target, aln in state.alignments.items():
        n = len(aln.consensus)
        if n == 0:
            continue

        if n < min_region_len:
            mean_cons = sum(aln.conservation_scores) / n
            mean_ent = sum(aln.entropy_bits) / n
            state.regions[target] = [
                ConservedRegion(
                    target=target,
                    start=0,
                    end=n,
                    length=n,
                    mean_conservation=round(mean_cons, 4),
                    mean_entropy=round(mean_ent, 4),
                )
            ]
            continue

        regions: list[ConservedRegion] = []
        start = 0
        while start + min_region_len <= n:
            end = min(n, start + max(min_region_len, 120))
            cons_slice = aln.conservation_scores[start:end]
            ent_slice = aln.entropy_bits[start:end]
            mean_cons = sum(cons_slice) / len(cons_slice)
            mean_ent = sum(ent_slice) / len(ent_slice)
            if mean_cons >= min_conservation:
                regions.append(
                    ConservedRegion(
                        target=target,
                        start=start,
                        end=end,
                        length=end - start,
                        mean_conservation=round(mean_cons, 4),
                        mean_entropy=round(mean_ent, 4),
                    )
                )
            start += max(20, min_region_len // 2)

        if not regions:
            mean_cons = sum(aln.conservation_scores) / n
            mean_ent = sum(aln.entropy_bits) / n
            regions.append(
                ConservedRegion(
                    target=target,
                    start=0,
                    end=n,
                    length=n,
                    mean_conservation=round(mean_cons, 4),
                    mean_entropy=round(mean_ent, 4),
                )
            )

        state.regions[target] = regions

    state.completed_stages.append("P4")
    return state
