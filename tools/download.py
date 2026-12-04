#!/usr/bin/env python3
"""Restore the original Thermo RAW files recorded in the dataset manifests."""

import argparse
import csv
import ftplib
import hashlib
import http.client
import shutil
import ssl
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.parse import quote, unquote, urlsplit
from urllib.request import urlopen


ROOT = Path(__file__).resolve().parents[1]
DATASETS = ("eclipse", "exploris-480", "fusion-lumos", "astral")
BLOCK = 1024 * 1024


def matches(path, size, sha256):
    if not path.is_file() or path.stat().st_size != size:
        return False
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(BLOCK), b""):
            digest.update(block)
    return digest.hexdigest() == sha256


def sources(url):
    parts = urlsplit(url)
    if parts.hostname == "massive-ftp.ucsd.edu":
        # MassIVE's HTTPS endpoint uses the accession-relative path (no /v04/).
        _, _, dataset_path = parts.path.lstrip("/").partition("/")
        yield "https://massive.ucsd.edu/ProteoSAFe/DownloadResultFile?file=f." + quote(unquote(dataset_path))
    if parts.hostname == "ftp.pride.ebi.ac.uk":
        yield "https://g-a8b222.dd271.03c0.data.globus.org" + parts.path
    yield url


def transfer(url, stream):
    parts = urlsplit(url)
    if parts.scheme == "ftp":
        with ftplib.FTP_TLS(context=ssl.create_default_context(), timeout=60) as ftp:
            ftp.connect(parts.hostname)
            ftp.login()
            ftp.prot_p()
            ftp.retrbinary("RETR " + unquote(parts.path), stream.write, blocksize=BLOCK)
    else:
        with urlopen(url, timeout=60) as response:
            shutil.copyfileobj(response, stream, length=BLOCK)


def restore(dataset, row):
    path = ROOT / dataset / "raw" / row["filename"]
    size = int(row["bytes"])
    if matches(path, size, row["sha256"]):
        print(f"Verified {dataset}/{path.name}", flush=True)
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    for url in sources(row["source_url"]):
        print(f"Downloading {dataset}/{path.name} from {urlsplit(url).hostname}", flush=True)
        with tempfile.NamedTemporaryFile(dir=path.parent, suffix=".part", delete=False) as tmp:
            staged = Path(tmp.name)
        try:
            with staged.open("wb") as stream:
                transfer(url, stream)
            if not matches(staged, size, row["sha256"]):
                raise ValueError("Downloaded bytes differ from the manifest")
            staged.replace(path)
            return
        except (OSError, EOFError, ftplib.Error, http.client.HTTPException, ValueError) as error:
            print(f"{url}: {error}", file=sys.stderr, flush=True)
        finally:
            if staged.exists():
                staged.unlink()
    raise SystemExit(f"Could not restore {path.name}. Rerun to retry this file.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("datasets", nargs="*", metavar="DATASET",
                        help="default: all four; options: " + ", ".join(DATASETS))
    args = parser.parse_args()
    selected = args.datasets or DATASETS
    for dataset in selected:
        if dataset not in DATASETS:
            parser.error(f"unknown dataset {dataset!r}; choose from {', '.join(DATASETS)}")
    for dataset in dict.fromkeys(selected):
        with (ROOT / dataset / "runs.tsv").open(encoding="utf-8", newline="") as manifest:
            rows = list(csv.DictReader(manifest, delimiter="\t"))
        with ThreadPoolExecutor(max_workers=3) as pool:
            futures = [pool.submit(restore, dataset, row) for row in rows]
            for future in futures:
                future.result()
        print(f"{dataset} ready", flush=True)


if __name__ == "__main__":
    main()
