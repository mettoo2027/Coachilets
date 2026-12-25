from __future__ import annotations

from core.state import AmpliconCandidateSet, AssayType, OligoCandidate, ProjectState

_COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def _revcomp(seq: str) -> str:
    return seq.translate(_COMP)[::-1]


def _gc_pct(seq: str) -> float:
    if not seq:
        return 0.0
    gc = seq.count("G") + seq.count("C")
    return round((gc / len(seq)) * 100.0, 2)


def _approx_tm_c(seq: str) -> float:
    # تقریب سریع و آفلاین بر پایه محتوای GC و طول
    if not seq:
        return 0.0
    gc = seq.count("G") + seq.count("C")
    if len(seq) < 14:
        return round(2.0 * (len(seq) - gc) + 4.0 * gc, 2)
    return round(64.9 + 41.0 * (gc - 16.4) / len(seq), 2)


def p5_candidates(
    state: ProjectState,
    *,
    max_sets_per_target: int = 12,
    relax_factor: float = 1.0,
) -> ProjectState:
    """تولید جفت پرایمر و پروب از نواحی حفاظت‌شده با اعمال relax_factor."""
    gc_min = max(25.0, 40.0 - 10.0 * (relax_factor - 1.0))
    gc_max = min(80.0, 65.0 + 10.0 * (relax_factor - 1.0))
    tm_min = max(50.0, 56.0 - 4.0 * (relax_factor - 1.0))
    tm_max = min(72.0, 66.0 + 4.0 * (relax_factor - 1.0))
    need_probe = state.request.assay_type == AssayType.QPCR_TAQMAN

    candidates_by_target: dict[str, list[AmpliconCandidateSet]] = {}

    for target, regions in state.regions.items():
        aln = state.alignments.get(target)
        if not aln:
            continue
        seq = aln.consensus
        found: list[AmpliconCandidateSet] = []

        for reg in regions:
            reg_seq = seq[reg.start : reg.end]
            if len(reg_seq) < 60:
                continue

            for fw_len in (20, 22):
                for offset in range(0, min(20, len(reg_seq) - 55), 5):
                    fw_seq = reg_seq[offset : offset + fw_len]
                    rv_start = max(offset + fw_len + 20, len(reg_seq) - 22 - offset)
                    rv_seq_raw = reg_seq[rv_start : rv_start + 20]
                    if len(rv_seq_raw) < 18:
                        continue
                    rv_seq = _revcomp(rv_seq_raw)

                    fw_tm = _approx_tm_c(fw_seq)
                    rv_tm = _approx_tm_c(rv_seq)
                    fw_gc = _gc_pct(fw_seq)
                    rv_gc = _gc_pct(rv_seq)

                    if not (gc_min <= fw_gc <= gc_max and gc_min <= rv_gc <= gc_max):
                        continue
                    if not (tm_min <= fw_tm <= tm_max and tm_min <= rv_tm <= tm_max):
                        continue

                    fw = OligoCandidate(
                        role="forward",
                        target=target,
                        region_start=reg.start,
                        region_end=reg.end,
                        start=reg.start + offset,
                        end=reg.start + offset + fw_len,
                        sequence=fw_seq,
                        length=fw_len,
                        tm_c=fw_tm,
                        gc_pct=fw_gc,
                        dg_3prime_kcal=-2.0,
                        dg_hairpin_kcal=-1.5,
                        quality_score=0.9,
                    )
                    rv = OligoCandidate(
                        role="reverse",
                        target=target,
                        region_start=reg.start,
                        region_end=reg.end,
                        start=reg.start + rv_start,
                        end=reg.start + rv_start + len(rv_seq_raw),
                        sequence=rv_seq,
                        length=len(rv_seq),
                        tm_c=rv_tm,
                        gc_pct=rv_gc,
                        dg_3prime_kcal=-2.0,
                        dg_hairpin_kcal=-1.5,
                        quality_score=0.9,
                    )

                    probe = None
                    if need_probe:
                        mid = (offset + fw_len + rv_start) // 2
                        probe_options = []
                        for probe_offset in range(-10, 11, 5):
                            probe_start = mid + probe_offset - 11
                            probe_end = probe_start + 22
                            if probe_start < offset + fw_len or probe_end > rv_start:
                                continue
                            p_seq = reg_seq[probe_start:probe_end]
                            if len(p_seq) < 18:
                                continue
                            probe_tm = _approx_tm_c(p_seq)
                            probe_gc = _gc_pct(p_seq)
                            if not (gc_min <= probe_gc <= gc_max and tm_min <= probe_tm <= tm_max):
                                continue
                            score = abs(probe_tm - fw_tm) + abs(probe_tm - rv_tm)
                            probe_options.append((score, probe_start, probe_end, p_seq, probe_tm, probe_gc))
                        if not probe_options:
                            continue
                        _, probe_start, probe_end, p_seq, probe_tm, probe_gc = min(probe_options)
                        probe = OligoCandidate(
                            role="probe",
                            target=target,
                            region_start=reg.start,
                            region_end=reg.end,
                            start=reg.start + probe_start,
                            end=reg.start + probe_end,
                            sequence=p_seq,
                            length=len(p_seq),
                            tm_c=probe_tm,
                            gc_pct=probe_gc,
                            dg_3prime_kcal=-1.5,
                            dg_hairpin_kcal=-1.0,
                            quality_score=0.88,
                        )

                    tm_delta = round(abs(fw_tm - rv_tm), 2)
                    pair_score = round(max(0.0, 1.0 - (tm_delta / 10.0)), 3)
                    amp_len = (rv_start + len(rv_seq_raw)) - offset

                    found.append(
                        AmpliconCandidateSet(
                            target=target,
                            forward=fw,
                            reverse=rv,
                            probe=probe,
                            amplicon_len=amp_len,
                            tm_delta_c=tm_delta,
                            pair_score=pair_score,
                        )
                    )
                    if len(found) >= max_sets_per_target:
                        break
                if len(found) >= max_sets_per_target:
                    break
            if len(found) >= max_sets_per_target:
                break

        candidates_by_target[target] = sorted(found, key=lambda x: x.pair_score, reverse=True)

    state.candidates = candidates_by_target
    state.completed_stages.append("P5")
    return state
