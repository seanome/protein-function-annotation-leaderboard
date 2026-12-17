"""Export every taxon in the pinned NCBI snapshot for static search and browsing."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path

import polars as pl


def write_gzip(path, value):
    raw = json.dumps(value, ensure_ascii=False, separators=(",", ":")).encode()
    with path.open("wb") as f, gzip.GzipFile(filename="", mode="wb", fileobj=f, mtime=0) as g:
        g.write(raw)


def build(raw, out, sources):
    out.mkdir(parents=True, exist_ok=True)
    for folder in ("names", "nodes"):
        (out / folder).mkdir(exist_ok=True)
        for old in (out / folder).glob("*.gz"):
            old.unlink()
    nodes = pl.read_parquet(raw / "taxonomy_nodes.parquet").sort("taxid")
    assert nodes["taxid"].n_unique() == nodes.height and nodes["name"].null_count() == 0
    assert not nodes.filter(~pl.col("parent").is_in(nodes["taxid"].implode())).height
    children = nodes.filter(pl.col("taxid") != pl.col("parent")).sort(["parent", "name", "taxid"]) \
        .group_by("parent", maintain_order=True).agg(pl.col("taxid").alias("children"))
    tree = nodes.join(children, left_on="taxid", right_on="parent", how="left").sort("taxid")
    files, bucket, rows = [], None, {}
    for t, parent, rank, name, common, kids in tree.iter_rows():
        b = t // 10000
        if bucket is not None and b != bucket:
            write_gzip(out / "nodes" / f"{bucket}.json.gz", rows)
            files.append(bucket)
            rows = {}
        bucket = b
        rows[str(t)] = [name, rank, parent, kids or []]
    if rows:
        write_gzip(out / "nodes" / f"{bucket}.json.gz", rows)
        files.append(bucket)
    del tree, children
    scientific = nodes.select("taxid", "rank", pl.col("name").alias("label"), pl.col("name").alias("key"))
    aliases = pl.read_parquet(raw / "taxonomy_other_names.parquet").join(
        nodes.select("taxid", "rank", pl.col("name").alias("scientific")), on="taxid", how="inner") \
        .with_columns((pl.col("name") + " (" + pl.col("scientific") + ")").alias("label"))
    whole = aliases.select("taxid", "rank", "label", pl.col("name").alias("key"))
    words = aliases.filter(pl.col("name_class").is_in(["common name", "genbank common name"])) \
        .with_columns(pl.col("name").str.split(" ").alias("key")).explode("key") \
        .select("taxid", "rank", "label", "key")
    names = pl.concat([scientific, whole, words]).with_columns(
        pl.col("key").str.to_lowercase().str.replace_all(r"\s+", " ").str.strip_chars()) \
        .filter(pl.col("key") != "").unique().sort(["key", "taxid", "label", "rank"])
    shards = []
    for i, chunk in enumerate(names.iter_slices(5000)):
        filename = f"{i}.json.gz"
        write_gzip(out / "names" / filename, chunk.select("key", "label", "taxid", "rank").rows())
        shards.append([chunk["key"][0], chunk["key"][-1], filename, chunk.height])
    merged = pl.read_parquet(raw / "taxonomy_merged.parquet")
    write_gzip(out / "merged.json.gz", {str(a): b for a, b in merged.iter_rows()})
    manifest = {"taxa": nodes.height, "search_entries": names.height, "source": sources["ncbi_taxdump"],
                "node_bucket_size": 10000, "node_buckets": files, "search_shards": shards,
                "input_sha256": {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in
                                 [raw / "taxonomy_nodes.parquet", raw / "taxonomy_other_names.parquet", raw / "taxonomy_merged.parquet"]}}
    (out / "manifest.json").write_text(json.dumps(manifest, ensure_ascii=False, indent=1) + "\n")
    print(f"Exported {nodes.height:,} taxa and {names.height:,} search entries in {len(shards)} bounded name files", flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--raw", type=Path, required=True)
    ap.add_argument("--out", type=Path, default=Path("data/organism/web/taxonomy"))
    a = ap.parse_args()
    build(a.raw, a.out, json.loads(Path("data/organism/sources.json").read_text()))
