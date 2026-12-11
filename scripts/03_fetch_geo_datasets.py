#!/usr/bin/env python3
"""Phase 0 Data Fetcher: Download raw public RNA-seq files for R1 (SEQC GSE49712),
R4 (Bottomly ReCount), and R5 (GSE63310) into data/raw/ and record SHA-256 checksums."""

from __future__ import annotations

import hashlib
import json
import pathlib
import sys
import urllib.request

ROOT = pathlib.Path(__file__).resolve().parent.parent
RAW_DIR = ROOT / "data" / "raw"
RAW_DIR.mkdir(parents=True, exist_ok=True)

TARGETS = [
    {
        "id": "R1_SEQC_GSE49712_counts",
        "filename": "GSE49712_HTSeq.txt.gz",
        "urls": [
            "https://www.ncbi.nlm.nih.gov/geo/download/?acc=GSE49712&format=file&file=GSE49712_HTSeq.txt.gz",
            "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE49nnn/GSE49712/suppl/GSE49712_HTSeq.txt.gz",
        ],
    },
    {
        "id": "R1_SEQC_GSE49712_matrix",
        "filename": "GSE49712_series_matrix.txt.gz",
        "urls": [
            "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE49nnn/GSE49712/matrix/GSE49712_series_matrix.txt.gz",
        ],
    },
    {
        "id": "R4_Bottomly_counts",
        "filename": "bottomly_count_table.txt",
        "urls": [
            "https://bowtie-bio.sourceforge.net/recount/countTables/bottomly_count_table.txt",
            "http://bowtie-bio.sourceforge.net/recount/countTables/bottomly_count_table.txt",
        ],
    },
    {
        "id": "R4_Bottomly_pheno",
        "filename": "bottomly_phenodata.txt",
        "urls": [
            "https://bowtie-bio.sourceforge.net/recount/phenotypeTables/bottomly_phenodata.txt",
            "http://bowtie-bio.sourceforge.net/recount/phenotypeTables/bottomly_phenodata.txt",
        ],
    },
    {
        "id": "R5_GSE63310_raw_tar",
        "filename": "GSE63310_RAW.tar",
        "urls": [
            "https://www.ncbi.nlm.nih.gov/geo/download/?acc=GSE63310&format=file",
            "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE63nnn/GSE63310/suppl/GSE63310_RAW.tar",
        ],
    },
    {
        "id": "R5_GSE63310_matrix",
        "filename": "GSE63310_series_matrix.txt.gz",
        "urls": [
            "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE63nnn/GSE63310/matrix/GSE63310_series_matrix.txt.gz",
        ],
    },
    {
        "id": "R2_parathyroidSE_bioc319_tarball",
        "filename": "parathyroidSE_1.42.0.tar.gz",
        "urls": [
            "https://bioconductor.org/packages/3.19/data/experiment/src/contrib/parathyroidSE_1.42.0.tar.gz",
        ],
    },
]


def sha256_path(path: pathlib.Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def download_one(item: dict) -> dict:
    dest = RAW_DIR / item["filename"]
    used_url = None
    if dest.exists() and dest.stat().st_size > 0:
        print(f"[skip] {item['filename']} already exists ({dest.stat().st_size} bytes)")
        used_url = "cached"
    else:
        last_err = None
        for url in item["urls"]:
            try:
                print(f"[fetch] {item['filename']} <- {url}")
                req = urllib.request.Request(url, headers={"User-Agent": "BioSeeki-Audit/1.0"})
                with urllib.request.urlopen(req, timeout=180) as resp, dest.open("wb") as out:
                    while True:
                        buf = resp.read(1 << 18)
                        if not buf:
                            break
                        out.write(buf)
                if dest.stat().st_size == 0:
                    raise RuntimeError("downloaded 0 bytes")
                used_url = url
                print(f"[ok]    {item['filename']} ({dest.stat().st_size} bytes)")
                break
            except Exception as exc:  # noqa: BLE001
                last_err = exc
                if dest.exists():
                    dest.unlink()
                print(f"[warn]  failed {url}: {exc}", file=sys.stderr)
        if used_url is None:
            raise RuntimeError(f"All mirrors failed for {item['filename']}: {last_err}")
    return {
        "id": item["id"],
        "filename": item["filename"],
        "bytes": dest.stat().st_size,
        "sha256": sha256_path(dest),
        "source_url": used_url,
    }


def main() -> int:
    records = [download_one(item) for item in TARGETS]
    manifest_path = RAW_DIR / "raw_download_manifest.json"
    manifest_path.write_text(json.dumps(records, indent=2) + "\n", encoding="utf-8")
    print(f"\nWrote manifest: {manifest_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
