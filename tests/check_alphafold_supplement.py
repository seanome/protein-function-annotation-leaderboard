"""Replay saved API responses and reject inconsistent supplementary counts."""
import json
import sys
import tempfile
from email.message import Message
from pathlib import Path
from urllib.error import HTTPError

import polars as pl

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts/organism"))
import fetch
import supplement_alphafold as supplement
from supplement_alphafold import validate


def main():
    data = ROOT / "data/organism"
    rows = json.loads((data / "alphafold_supplement.json").read_text())["species"]
    table = {r["upid"]: r for r in pl.read_parquet(data / "alphafold_counts.parquet").iter_rows(named=True)}
    for species in rows:
        responses = {r["url"]: r for r in species["responses"]}
        assert len(responses) == 23
        used = set()

        def replay(url, **kwargs):
            used.add(url)
            r = responses[url]
            if r.get("http_status") == 404:
                raise HTTPError(url, 404, "No matches", {}, None)
            headers = Message()
            # HTTP field names are case insensitive, including lower-case API responses.
            if r.get("total_results") is not None:
                headers["x-total-results"] = r["total_results"]
                headers["x-uniprot-release"] = r["uniprot_release"]
            return headers, json.dumps(r["response"]).encode()

        row = fetch.af_counts({"upid": species["counts"]["upid"], "taxid": species["taxid"]}, request=replay)
        assert row == species["counts"] == table[row["upid"]]
        assert len(used) == 23
        assert species["independent_check"]["unique_accessions"] == row["proteome_entries_with_afdb"]
        validate(row)
        invalid = dict(row, afdb_models=row["afdb_models"] + 1)
        try:
            validate(invalid)
        except AssertionError:
            pass
        else:
            raise AssertionError("Accepted an inconsistent histogram")
    # Rebuild the supplement from an old table, including zero-result HTTP responses.
    responses = {r["url"]: r for species in rows for r in species["responses"]}
    streams = {r["independent_check"]["url"]: r for r in rows}
    def saved_request(url, **kwargs):
        headers = Message()
        if url in streams:
            species = streams[url]
            headers["x-uniprot-release"] = species["counts"]["uniprot_release"]
            n = species["counts"]["proteome_entries_with_afdb"]
            return headers, ("Entry\n" + "".join(f"test{i}\n" for i in range(n))).encode()
        r = responses[url]
        if r.get("http_status") == 404:
            raise HTTPError(url, 404, "No matches", {}, None)
        if r.get("total_results") is not None:
            headers["x-total-results"] = r["total_results"]
            headers["x-uniprot-release"] = r["uniprot_release"]
        return headers, json.dumps(r["response"]).encode()
    with tempfile.TemporaryDirectory() as td:
        supplement.OUT = Path(td)
        supplement.EVIDENCE = Path(td) / "alphafold_supplement.json"
        ids = [r["counts"]["upid"] for r in rows]
        original = pl.read_parquet(data / "alphafold_counts.parquet")
        original.filter(~pl.col("upid").is_in(ids)).write_parquet(Path(td) / "alphafold_counts.parquet")
        (Path(td) / "lookups.jsonl").write_bytes((data / "lookups.jsonl").read_bytes())
        fetch.get = saved_request
        supplement.main()
        assert pl.read_parquet(Path(td) / "alphafold_counts.parquet").equals(original)
        supplement.main()  # A repeated run must preserve all rows without fetching.
    def failed(url, **kwargs):
        raise HTTPError(url, 503, "Unavailable", {}, None)
    try:
        fetch.afdb_count("taxId:81824", request=failed)
    except HTTPError:
        pass
    else:
        raise AssertionError("An API outage was accepted as zero models")
    print(f"Replayed all 23 count queries for {len(rows)} species; independent counts and failure checks passed")


if __name__ == "__main__":
    main()
