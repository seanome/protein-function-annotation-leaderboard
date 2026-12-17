"""Fetch missing counts for the requested protist pages, preserving the older snapshot.

Run from the repository root: python scripts/organism/supplement_alphafold.py
The saved responses record each URL, retrieval time, release and count. A failed
request stops the update; it is never written as a zero count.
"""
import json
import hashlib
import urllib.parse
import urllib.error
from pathlib import Path

import polars as pl
import fetch

OUT = Path("data/organism")
EVIDENCE = OUT / "alphafold_supplement.json"


def validate(row):
    assert 0 <= row["proteome_entries_with_afdb"] <= row["proteome_entries"]
    bands = [row[f"plddt_{lo:02d}_{lo + 5:03d}"] for lo in range(0, 100, 5)]
    assert all(isinstance(n, int) and n >= 0 for n in bands)
    assert sum(bands) == row["afdb_models"], "pLDDT bands do not sum to the model total"
    assert row["uniprot_release"], "Missing UniProt release"


def main():
    table = pl.read_parquet(OUT / "alphafold_counts.parquet")
    done = set(table["upid"])
    pages = [json.loads(line) for line in (OUT / "lookups.jsonl").read_text().splitlines()]
    todo = [r for r in pages if r["proteome"] and r["proteome"]["upid"] not in done
            and any(a["taxid"] in fetch.ANNOTATION_CLADES for a in r["lineage"])]
    saved = json.loads(EVIDENCE.read_text()) if EVIDENCE.exists() else {"species": []}
    additions = []
    for rec in todo:
        responses = []

        def request(url, **kwargs):
            try:
                headers, body = fetch.get(url, tries=3, timeout=45)
            except urllib.error.HTTPError as error:
                if error.code == 404 and url.startswith(fetch.AFDB + "?"):
                    responses.append({"url": url, "fetched_utc": fetch.now(), "http_status": 404,
                                      "response": {"numFound": 0}})
                raise
            payload = json.loads(body)
            responses.append({"url": url, "fetched_utc": fetch.now(),
                              "uniprot_release": headers.get("X-UniProt-Release"),
                              "total_results": headers.get("X-Total-Results"), "response": payload})
            return headers, body

        print(f'Fetching {rec["name"]}: {rec["proteome"]["upid"]}', flush=True)
        row = fetch.af_counts(rec["proteome"], request=request)
        validate(row)
        releases = {r["uniprot_release"] for r in responses if r.get("uniprot_release")}
        assert releases == {row["uniprot_release"]}, "UniProt release changed during fetch"
        query = f'proteome:{row["upid"]} AND database:alphafolddb'
        url = f'{fetch.UNIPROT}/uniprotkb/stream?query={urllib.parse.quote(query)}&format=tsv&fields=accession'
        headers, body = fetch.get(url, tries=3, timeout=120)
        lines = body.decode().splitlines()
        assert lines[0] == "Entry"
        assert len(lines) - 1 == len(set(lines[1:])) == row["proteome_entries_with_afdb"]
        assert headers.get("X-UniProt-Release") == row["uniprot_release"]
        independent = {"url": url, "fetched_utc": fetch.now(),
                       "uniprot_release": headers.get("X-UniProt-Release"),
                       "unique_accessions": len(lines) - 1, "sha256": hashlib.sha256(body).hexdigest()}
        assert len(responses) == 23
        additions.append(row)
        saved["species"].append({"taxid": rec["taxid"], "name": rec["name"],
                                 "fetched_utc": fetch.now(), "counts": row, "responses": responses,
                                 "independent_check": independent})
        print(f'{row["proteome_entries_with_afdb"]}/{row["proteome_entries"]} proteins; '
              f'{row["afdb_models"]} models', flush=True)
    if additions:
        updated = pl.concat([table, pl.DataFrame(additions).cast(table.schema)]).sort("upid")
        assert updated["upid"].n_unique() == updated.height
        EVIDENCE.write_text(json.dumps(saved, indent=2) + "\n")
        updated.write_parquet(OUT / "alphafold_counts.parquet")
    print(f"Added {len(additions)} species; existing counts retained", flush=True)


if __name__ == "__main__":
    main()
