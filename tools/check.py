#!/usr/bin/env python3
"""Check a five-run DIA-NN result against the fixture's positive and negative controls."""
import argparse
import csv
import hashlib
import json
from pathlib import Path

import duckdb


def rows(path):
    with path.open() as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dataset", type=Path)
    parser.add_argument("results", type=Path, nargs="?", help="defaults to DATASET/validation")
    parser.add_argument("--protein-groups", action="store_true",
                        help="check the larger FASTA and its final protein-group matrix")
    args = parser.parse_args()
    data = args.dataset
    reference = data / "validation"
    if args.protein_groups:
        reference = reference / "protein-groups"
    results = args.results or reference
    fasta = data / ("protein-groups.fasta" if args.protein_groups else "test.fasta")
    expected_hash = json.loads((reference / "summary.json").read_text())["fasta_sha256"]
    if hashlib.sha256(fasta.read_bytes()).hexdigest() != expected_hash:
        raise SystemExit(f"FASTA integrity check failed for {fasta}")
    runs = rows(data / "runs.tsv")
    controls = rows(data / "proteins.tsv")
    expected = {Path(row["filename"]).stem for row in runs}
    if len(runs) != 5 or len(expected) != 5:
        raise SystemExit("Expected five distinct runs")
    for row in runs:
        path = data / "raw" / row["filename"]
        with path.open("rb") as stream:
            digest = hashlib.sha256()
            for block in iter(lambda: stream.read(1024 * 1024), b""):
                digest.update(block)
        if path.stat().st_size != int(row["bytes"]) or digest.hexdigest() != row["sha256"]:
            raise SystemExit(f"RAW integrity check failed for {path}")
    anchors = {r["accession"] for r in controls if r["role"] == "positive_anchor"}
    negatives = {r["accession"] for r in controls if r["role"] == "expected_absent"}
    if len(anchors) < 2 or len(negatives) != 2:
        raise SystemExit("Missing controls")
    query = """
        SELECT Run, "Protein.Ids", count(DISTINCT "Stripped.Sequence")
        FROM read_parquet(?)
        WHERE NOT Decoy AND "Q.Value" <= 0.01 AND "Global.Q.Value" <= 0.01
            AND "Precursor.Quantity" > 0
        GROUP BY ALL
    """
    with duckdb.connect() as connection:
        for name in ["report-first-pass.parquet", "report.parquet"]:
            values = connection.execute(query, [str(results / name)]).fetchall()
            if {run for run, _, _ in values} != expected:
                raise SystemExit(f"{name} run names differ from the manifest")
            accepted_ids = connection.execute(
                'SELECT DISTINCT "Protein.Ids" FROM read_parquet(?) WHERE NOT Decoy AND "Q.Value" <= 0.01',
                [str(results / name)],
            ).fetchall()
            if any(negatives.intersection(ids.split(";")) for ids, in accepted_ids):
                raise SystemExit(f"{name} contains an expected-absent control")
            for run in sorted(expected):
                present = {ids for r, ids, peptides in values if r == run and peptides >= 2}
                if not args.protein_groups and anchors - present:
                    raise SystemExit(f"{name} {run} missing anchors: {sorted(anchors - present)}")
            print(f"{name} passed for all five runs")
        if args.protein_groups:
            group_query = """
                SELECT Run, count(DISTINCT "Protein.Group") FROM read_parquet(?)
                WHERE NOT Decoy AND "Q.Value" <= 0.01 AND "Global.Q.Value" <= 0.01
                    AND "Global.PG.Q.Value" <= 0.01 AND "Precursor.Quantity" > 0
                GROUP BY Run
            """
            groups = dict(connection.execute(group_query, [str(results / "report.parquet")]).fetchall())
            if set(groups) != expected or min(groups.values()) < 1:
                raise SystemExit("Missing global 1% protein-group evidence")
            matrix = rows(results / "report.pg_matrix.tsv")
            if not matrix:
                raise SystemExit("Empty protein-group matrix")
            columns = {Path(col).stem: col for col in matrix[0] if col.endswith(".raw")}
            if set(columns) != expected:
                raise SystemExit("Unexpected runs in protein-group matrix")
            for run, col in columns.items():
                if not any(row[col] and float(row[col]) > 0 for row in matrix):
                    raise SystemExit(f"No measured protein-group quantities for {run}")
            print(f"Protein-group matrix passed with {len(matrix)} rows")
    if not (results / "empirical.parquet.skyline.speclib").stat().st_size:
        raise SystemExit("Empty Skyline spectral library")


if __name__ == "__main__":
    main()
