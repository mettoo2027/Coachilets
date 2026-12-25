from __future__ import annotations

import csv
import shutil
import subprocess
import tempfile
from dataclasses import dataclass
from pathlib import Path
from typing import Protocol

from core.state import ProjectState


class HostScreener(Protocol):
    def max_identity_3prime(self, primer_seq: str) -> float: ...


class OfflineKmerHostScreener:
    """غربالگر آفلاین مبتنی بر k-mer انتهای 3'."""

    def __init__(self, host_sequences: list[str] | None = None, k: int = 13) -> None:
        self.k = k
        self.kmers: set[str] = set()
        for seq in host_sequences or []:
            clean = "".join(c for c in seq.upper() if c in "ACGT")
            for i in range(0, max(0, len(clean) - k + 1)):
                self.kmers.add(clean[i : i + k])

    def max_identity_3prime(self, primer_seq: str) -> float:
        clean = "".join(c for c in primer_seq.upper() if c in "ACGT")
        if not clean or not self.kmers:
            return 0.0
        tail = clean[-min(len(clean), 18) :]
        if len(tail) < self.k:
            return 0.0
        hits = sum(
            1
            for i in range(0, len(tail) - self.k + 1)
            if tail[i : i + self.k] in self.kmers
        )
        possible = len(tail) - self.k + 1
        return round(min(1.0, hits / possible), 3) if possible > 0 else 0.0


@dataclass
class BlastScreenStatus:
    available: bool
    binary_path: str | None = None
    db_path: str | None = None
    last_error: str | None = None


class BlastHostScreener:
    """غربالگر عمومی میزبان/پس‌زمینه بر پایه BLAST+ محلی با مدیریت خطای نبود باینری یا دیتابیس."""

    def __init__(
        self,
        db_prefix: str | Path,
        *,
        binary_path: str | None = None,
        tail_len: int = 18,
        timeout_sec: float = 15.0,
        evalue: float = 10.0,
        word_size: int = 7,
        fallback_screener: HostScreener | None = None,
    ) -> None:
        self.db_prefix = Path(db_prefix)
        self.tail_len = tail_len
        self.timeout_sec = timeout_sec
        self.evalue = evalue
        self.word_size = word_size
        self.fallback_screener = fallback_screener or OfflineKmerHostScreener()

        resolved_bin = binary_path or shutil.which("blastn")
        db_exists = self._has_blast_db(self.db_prefix)

        if not resolved_bin:
            self.status = BlastScreenStatus(
                available=False,
                binary_path=None,
                db_path=str(self.db_prefix),
                last_error="BINARY_NOT_FOUND: باینری blastn در PATH یافت نشد.",
            )
        elif not db_exists:
            self.status = BlastScreenStatus(
                available=False,
                binary_path=resolved_bin,
                db_path=str(self.db_prefix),
                last_error=f"DB_NOT_FOUND: فایل‌های ایندکس BLAST برای {self.db_prefix} یافت نشد.",
            )
        else:
            self.status = BlastScreenStatus(
                available=True,
                binary_path=resolved_bin,
                db_path=str(self.db_prefix),
                last_error=None,
            )

    @staticmethod
    def _has_blast_db(prefix: Path) -> bool:
        parent = prefix.parent if str(prefix.parent) else Path(".")
        stem = prefix.name
        patterns = (f"{stem}.nin", f"{stem}.nhr", f"{stem}.nsq", f"{stem}.nal", f"{stem}.00.nin")
        return any((parent / pat).exists() for pat in patterns)

    def max_identity_3prime(self, primer_seq: str) -> float:
        clean = "".join(c for c in primer_seq.upper() if c in "ACGT")
        if not clean:
            return 0.0

        if not self.status.available or not self.status.binary_path:
            return self.fallback_screener.max_identity_3prime(clean)

        tail = clean[-min(len(clean), self.tail_len) :]

        with tempfile.TemporaryDirectory() as tmp:
            query_path = Path(tmp) / "query.fa"
            query_path.write_text(f">primer_3p\n{tail}\n", encoding="utf-8")

            cmd = [
                self.status.binary_path,
                "-task",
                "blastn-short",
                "-query",
                str(query_path),
                "-db",
                str(self.db_prefix),
                "-evalue",
                str(self.evalue),
                "-word_size",
                str(self.word_size),
                "-outfmt",
                "6 pident length qend qlen",
                "-max_target_seqs",
                "5",
            ]

            try:
                proc = subprocess.run(cmd, capture_output=True, text=True, timeout=self.timeout_sec, check=False)
            except (OSError, subprocess.TimeoutExpired) as exc:
                self.status.last_error = f"BLAST_EXEC_ERROR: {type(exc).__name__}: {exc}"
                return self.fallback_screener.max_identity_3prime(clean)

            if proc.returncode != 0:
                stderr_msg = (proc.stderr or "").strip().splitlines()
                summary = stderr_msg[-1] if stderr_msg else f"exit={proc.returncode}"
                self.status.last_error = f"BLAST_NONZERO_EXIT: {summary}"
                return self.fallback_screener.max_identity_3prime(clean)

            return self._parse_max_3prime_identity(proc.stdout, len(tail))

    @staticmethod
    def _parse_max_3prime_identity(stdout: str, query_len: int) -> float:
        if not stdout.strip() or query_len <= 0:
            return 0.0

        best = 0.0
        reader = csv.reader(stdout.splitlines(), delimiter="\t")
        for row in reader:
            if len(row) < 4:
                continue
            try:
                pident = float(row[0])
                aln_len = int(row[1])
                qend = int(row[2])
            except ValueError:
                continue

            touches_3prime = 1.0 if qend >= (query_len - 2) else 0.75
            coverage = min(1.0, aln_len / query_len)
            effective = (pident / 100.0) * coverage * touches_3prime
            if effective > best:
                best = effective
        return round(min(1.0, max(0.0, best)), 3)


def build_host_screener(
    *,
    blast_db_prefix: str | Path | None = None,
    blast_binary: str | None = None,
    fallback_sequences: list[str] | None = None,
) -> HostScreener:
    fallback = OfflineKmerHostScreener(host_sequences=fallback_sequences)
    if not blast_db_prefix:
        return fallback
    screener = BlastHostScreener(
        db_prefix=blast_db_prefix,
        binary_path=blast_binary,
        fallback_screener=fallback,
    )
    return screener if screener.status.available else fallback


def p6_specificity(
    state: ProjectState,
    *,
    host_screener: HostScreener | None = None,
    host_threshold: float = 0.80,
) -> ProjectState:
    screener = host_screener or OfflineKmerHostScreener()
    if isinstance(screener, BlastHostScreener) and not screener.status.available:
        state.add_warning(
            "P6",
            "BLAST_FALLBACK_USED",
            f"BLAST+ در دسترس نبود؛ از غربالگر جایگزین استفاده شد ({screener.status.last_error}).",
            is_relaxation=True,
            details={"db_path": screener.status.db_path, "error": screener.status.last_error},
        )

    for target, csets in state.candidates.items():
        for cset in csets:
            notes: list[str] = []
            max_hit = 0.0
            for oligo in (cset.forward, cset.reverse, cset.probe):
                if oligo is None:
                    continue
                sim = screener.max_identity_3prime(oligo.sequence)
                if sim >= host_threshold:
                    notes.append(f"HOST_HIT_{oligo.role}={sim}")
                    max_hit = max(max_hit, sim)
            cset.specificity_notes = notes
            cset.risk_level = "HIGH" if max_hit >= host_threshold else ("MEDIUM" if max_hit >= 0.6 else "LOW")

    state.completed_stages.append("P6")
    return state
