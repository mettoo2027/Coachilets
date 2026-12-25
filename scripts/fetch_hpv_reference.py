from __future__ import annotations

import argparse
import http.client
import json
import re
import sys
import time
import urllib.parse
from pathlib import Path

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
ENA_PORTAL = "https://www.ebi.ac.uk/ena/portal/api/search"
ENA_API = "https://www.ebi.ac.uk/ena/browser/api"
HPV_TYPES = ["31", "33", "45", "52", "58"]
_COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def request_url(url: str) -> str:
    parsed = urllib.parse.urlparse(url)
    if parsed.scheme != "https" or not parsed.hostname:
        raise ValueError(f"Only HTTPS URLs are allowed: {url}")
    path = parsed.path or "/"
    if parsed.query:
        path += f"?{parsed.query}"

    for attempt in range(3):
        connection = http.client.HTTPSConnection(parsed.hostname, parsed.port or 443, timeout=30)
        try:
            connection.request("GET", path, headers={"User-Agent": "Coachilets/1.0"})
            response = connection.getresponse()
            body = response.read().decode("utf-8")
            if response.status >= 400:
                raise RuntimeError(f"HTTP {response.status} for {url}")
            return body
        except Exception:
            if attempt == 2:
                raise
            time.sleep(2**attempt)
        finally:
            connection.close()
    raise RuntimeError("unreachable")


def ncbi_request(endpoint: str, params: dict[str, str]) -> str:
    return request_url(f"{EUTILS}/{endpoint}?{urllib.parse.urlencode(params)}")


def reverse_complement(sequence: str) -> str:
    return sequence.translate(_COMP)[::-1]


def parse_location(location: str, genome: str) -> str:
    simple = re.fullmatch(r"(\d+)\.\.(\d+)", location)
    complement = re.fullmatch(r"complement\((\d+)\.\.(\d+)\)", location)
    if simple:
        start, end = map(int, simple.groups())
        return genome[start - 1 : end]
    if complement:
        start, end = map(int, complement.groups())
        return reverse_complement(genome[start - 1 : end])
    raise ValueError(f"Unsupported gene location: {location}")


def parse_features(lines: list[str], prefix: str) -> list[dict[str, object]]:
    feature_pattern = re.compile(r"^(\S+)\s+(\S.*)$")
    features: list[dict[str, object]] = []
    current: dict[str, object] | None = None
    in_qualifiers = False

    for line in lines:
        if not line.startswith(prefix):
            continue
        content = line[len(prefix) :]
        match = feature_pattern.match(content)
        if match:
            if current is not None:
                features.append(current)
            current = {"key": match.group(1), "location": match.group(2).strip(), "qualifiers": []}
            in_qualifiers = False
            continue
        if current is None:
            continue
        stripped = content.strip()
        if stripped.startswith("/"):
            in_qualifiers = True
            current["qualifiers"].append(stripped)
        elif not in_qualifiers:
            current["location"] += stripped
        else:
            current["qualifiers"].append(stripped)
    if current is not None:
        features.append(current)
    return features


def find_gene_sequence(features: list[dict[str, object]], genome: str, gene: str) -> str:
    for feature in features:
        if feature["key"] != "CDS":
            continue
        qualifiers = feature["qualifiers"]
        if not any(re.search(rf"\b{re.escape(gene)}\b", item, re.IGNORECASE) for item in qualifiers):
            continue
        return parse_location(str(feature["location"]), genome)
    raise ValueError(f"Gene {gene} not found")


def extract_gene_genbank(genbank: str, gene: str) -> tuple[str, str]:
    lines = genbank.splitlines()
    features_index = next(i for i, line in enumerate(lines) if line.startswith("FEATURES"))
    origin_index = next(i for i, line in enumerate(lines) if line.startswith("ORIGIN"))
    version = re.search(r"^VERSION\s+(\S+)", genbank, re.MULTILINE)
    accession = version.group(1) if version else "unknown"
    genome = re.sub(r"[^A-Za-z]", "", genbank[origin_index + len("ORIGIN") :]).upper()
    features = parse_features(lines[features_index + 1 : origin_index], "     ")
    return accession, find_gene_sequence(features, genome, gene)


def extract_gene_embl(embl: str, gene: str) -> tuple[str, str]:
    lines = embl.splitlines()
    accession_match = re.search(r"^AC\s+(\S+);", embl, re.MULTILINE)
    accession = accession_match.group(1) if accession_match else "unknown"
    sq_index = next(i for i, line in enumerate(lines) if line.startswith("SQ"))
    genome = re.sub(r"[^A-Za-z]", "", "\n".join(lines[sq_index + 1 :])).upper()
    features = parse_features(lines, "FT   ")
    return accession, find_gene_sequence(features, genome, gene)


def fetch_ncbi_hpv_l1(hpv_type: str) -> tuple[str, str]:
    term = f'"Human papillomavirus type {hpv_type}"[Organism] AND "srcdb_refseq"[prop] AND ("complete genome"[Title] OR "genomic DNA"[Title])'
    search = ncbi_request(
        "esearch.fcgi",
        {"db": "nuccore", "term": term, "retmax": "1", "retmode": "json"},
    )
    ids = json.loads(search)["esearchresult"]["idlist"]
    if not ids:
        raise ValueError(f"No RefSeq genome found for HPV {hpv_type}")
    time.sleep(0.4)
    genbank = ncbi_request(
        "efetch.fcgi",
        {"db": "nuccore", "id": ids[0], "rettype": "gb", "retmode": "text"},
    )
    return extract_gene_genbank(genbank, "L1")


def fetch_ena_hpv_l1(hpv_type: str) -> tuple[str, str]:
    params = {
        "result": "sequence",
        "query": f'scientific_name="human papillomavirus {hpv_type}"',
        "fields": "accession,description,scientific_name,tax_id",
        "format": "json",
        "limit": "100",
    }
    search = request_url(f"{ENA_PORTAL}?{urllib.parse.urlencode(params)}")
    records = json.loads(search)
    candidates = [
        record
        for record in records
        if "complete genome" in record.get("description", "").lower()
        or "genomic dna" in record.get("description", "").lower()
    ]
    if not candidates:
        raise ValueError(f"No complete genome found in EBI/ENA for HPV {hpv_type}")
    accession = candidates[0]["accession"]
    time.sleep(0.4)
    embl = request_url(f"{ENA_API}/embl/{accession}")
    return extract_gene_embl(embl, "L1")


def fetch_hpv_l1(hpv_type: str) -> tuple[str, str]:
    try:
        return fetch_ncbi_hpv_l1(hpv_type)
    except Exception as ncbi_error:
        try:
            accession, sequence = fetch_ena_hpv_l1(hpv_type)
            print(f"HPV{hpv_type}: NCBI fallback to EBI/ENA ({ncbi_error})", file=sys.stderr)
            return f"ENA:{accession}", sequence
        except Exception as ena_error:
            raise RuntimeError(
                f"HPV {hpv_type}: NCBI failed ({ncbi_error}); EBI/ENA failed ({ena_error})"
            ) from ena_error


def main() -> int:
    parser = argparse.ArgumentParser(description="Fetch HPV L1 reference sequences from public sequence databases.")
    parser.add_argument("--output", default="hpv_l1.fasta", help="Output FASTA path.")
    parser.add_argument("--types", nargs="+", default=HPV_TYPES, help="HPV types.")
    args = parser.parse_args()

    records: list[tuple[str, str]] = []
    for hpv_type in args.types:
        accession, sequence = fetch_hpv_l1(hpv_type)
        records.append((f"HPV{hpv_type} L1 {accession}", sequence))
        print(f"HPV{hpv_type}: {accession}, {len(sequence)} bp")
        time.sleep(0.4)

    output = Path(args.output)
    with output.open("w", encoding="utf-8") as handle:
        for header, sequence in records:
            handle.write(f">{header}\n")
            for index in range(0, len(sequence), 80):
                handle.write(sequence[index : index + 80] + "\n")
    print(f"Wrote {len(records)} records to {output}")
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except Exception as exc:
        print(f"error: {exc}", file=sys.stderr)
        raise SystemExit(1)
