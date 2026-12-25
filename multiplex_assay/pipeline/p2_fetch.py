from __future__ import annotations

from typing import Protocol

from core.cache import DiskCache
from core.state import ProjectState, SequenceRecord


class TargetFetcher(Protocol):
    def fetch_target_records(self, target: str) -> list[tuple[str, str, bool]]: ...


def _parse_fasta(raw_fasta: str) -> list[tuple[str, str]]:
    records: list[tuple[str, str]] = []
    header: str | None = None
    chunks: list[str] = []

    for line in raw_fasta.splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if header is not None:
                records.append((header, "".join(chunks).upper()))
            header = line[1:].strip()
            chunks = []
        else:
            chunks.append(line)

    if header is not None:
        records.append((header, "".join(chunks).upper()))
    return records


def p2_fetch(
    state: ProjectState,
    *,
    cache: DiskCache | None = None,
    fetcher: TargetFetcher | None = None,
) -> ProjectState:
    """دریافت توالی‌ها از raw_fasta، کش دیسک آفلاین یا fetcher و حذف توالی‌های با N زیاد."""
    max_n = state.request.max_n_fraction
    parsed_fasta = _parse_fasta(state.request.raw_fasta) if state.request.raw_fasta else []

    for target in state.normalized_targets:
        raw_items: list[tuple[str, str, bool]] = []

        if parsed_fasta:
            matched = [
                (rid, seq, idx == 0)
                for idx, (rid, seq) in enumerate(parsed_fasta)
                if target in rid.upper()
            ]
            raw_items.extend(matched)
        elif cache is not None:
            cached = cache.get("seq_records", target)
            if cached:
                raw_items = [(r["id"], r["seq"], bool(r.get("is_ref", False))) for r in cached]

        if not raw_items and not state.request.offline_only and fetcher is not None:
            raw_items = fetcher.fetch_target_records(target)
            if cache is not None and raw_items:
                cache.set(
                    "seq_records",
                    target,
                    [{"id": rid, "seq": seq, "is_ref": is_ref} for rid, seq, is_ref in raw_items],
                )
        elif not raw_items and state.request.offline_only:
            state.add_warning(
                "P2",
                "OFFLINE_CACHE_MISS",
                f"در حالت آفلاین هیچ توالی یا کش محلی برای هدف {target} یافت نشد.",
                details={"target": target},
            )

        accepted: list[SequenceRecord] = []
        for rid, seq, is_ref in raw_items:
            clean = "".join(ch for ch in seq.upper() if ch.isalpha())
            if not clean:
                continue
            n_frac = clean.count("N") / len(clean)
            if n_frac > max_n:
                state.add_warning(
                    "P2",
                    "HIGH_N_DROPPED",
                    f"توالی {rid} برای هدف {target} به دلیل نسبت N بالا ({n_frac:.2%}) حذف شد.",
                    details={"target": target, "record_id": rid, "n_fraction": round(n_frac, 4)},
                )
                continue
            accepted.append(
                SequenceRecord(
                    record_id=rid,
                    target=target,
                    sequence=clean,
                    is_ref=is_ref,
                    n_fraction=round(n_frac, 4),
                )
            )

        state.sequences[target] = accepted

    state.completed_stages.append("P2")
    return state
