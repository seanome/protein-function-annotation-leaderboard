#!/usr/bin/env python3
"""Headless check of the built site against data/results.parquet and data/compute.parquet.

1. Leaderboard: render every chip combination (truth set x dedup x relative x stratum).
   For each tool and setting row, the page must show the parquet's numbers when the
   parquet has a row, and "—" with "not run" when it has none. Every "—" on the page
   must be a cell marked missing, and every missing cell must be a missing row.
2. Score against cost: render every combination for each of the three scores. The plotted
   markers must be exactly the rows with both a score and a measured cost.
3. Every page: no console errors, no broken internal links, and no horizontal page scroll
   at phone width (375 px).

Uses the installed Google Chrome through Playwright (channel="chrome").
"""

import argparse
import functools
import http.server
import itertools
import json
import socketserver
import sys
import threading
from pathlib import Path
from urllib.parse import urljoin, urlparse

import polars as pl
from playwright.sync_api import sync_playwright

ROOT = Path(__file__).resolve().parents[1]


def serve(site: Path) -> tuple[socketserver.TCPServer, str]:
    class Quiet(http.server.SimpleHTTPRequestHandler):
        def log_message(self, *args):
            pass

    handler = functools.partial(Quiet, directory=str(site))
    httpd = socketserver.TCPServer(("127.0.0.1", 0), handler)
    threading.Thread(target=httpd.serve_forever, daemon=True).start()
    return httpd, f"http://127.0.0.1:{httpd.server_address[1]}/"


def combos(meta: dict) -> list[dict]:
    rows = {r["id"]: r for r in meta["chiprows"]}
    vals = lambda rid: [c["value"] for g in rows[rid]["groups"] for c in g["chips"]]  # noqa: E731
    strata = [("all", "all")]
    for rid in ("identity", "length", "plddt", "ftype"):
        strata += [(rows[rid]["axis"], v) for v in vals(rid) if v != "all"]
    return [
        {"truth": t, "calls": c, "species": s, "axis": a, "stratum": st}
        for t, c, s, (a, st) in itertools.product(vals("truth"), vals("calls"), vals("species"), strata)
    ]


# Runs inside the page: render a batch of filter combinations and return what each shows.
SNAP_TABLE = """(batch) => batch.map((s) => {
  window.__lb.set(s);
  const rows = [...document.querySelectorAll('#lb tbody tr')].map((tr) => ({
    tool: tr.dataset.tool, setting: tr.dataset.setting,
    cells: [...tr.children].slice(2).map((td) => ({
      text: td.textContent.trim(), missing: td.dataset.missing || null, none: td.dataset.none || null,
      span: td.colSpan})),
  }));
  const dashes = (document.querySelector('#lb tbody').textContent.match(/—/g) || []).length;
  return {s, rows, dashes};
})"""

SNAP_PLOT = """(batch) => batch.map((s) => {
  window.__lb.set(s);
  const marks = [...document.querySelectorAll('#plot [data-tool]')].map((m) => m.dataset.tool + '|' + m.dataset.setting);
  return {s, marks, notplotted: document.getElementById('notplotted').textContent};
})"""


def fmt3(x):
    return f"{x:.3f}"


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--site", type=Path, default=ROOT / "docs")
    ap.add_argument("--data", type=Path, default=ROOT / "data")
    ap.add_argument("--batch", type=int, default=150)
    a = ap.parse_args()

    res = pl.read_parquet(a.data / "results.parquet").with_columns(
        pl.when(pl.col("dedup")).then(pl.lit("dedup")).otherwise(pl.lit("raw")).alias("calls"))
    comp = pl.read_parquet(a.data / "compute.parquet")
    expect = {
        (r["truth_set"], r["calls"], r["species"], r["stratum_axis"], r["stratum"], r["tool"], r["setting"]): r
        for r in res.iter_rows(named=True)
    }
    cexp = {(r["tool"], r["setting"], r["species"]): r for r in comp.iter_rows(named=True)}

    failures: list[str] = []
    stats = {"combinations": 0, "rows_checked": 0, "numbers_checked": 0, "dashes": 0,
             "missing_results_cells": 0, "missing_compute_cells": 0, "missing_reported_cells": 0,
             "plot_renders": 0, "markers_checked": 0}
    httpd, base = serve(a.site)
    console_errors: list[str] = []
    with sync_playwright() as p:
        browser = p.chromium.launch(channel="chrome", headless=True)
        page = browser.new_page()
        page.on("console", lambda m: console_errors.append(f"{page.url}: {m.text}") if m.type == "error" else None)
        page.on("pageerror", lambda e: console_errors.append(f"{page.url}: {e}"))

        # ---- 1. leaderboard ----
        page.goto(base + "index.html")
        meta = page.evaluate("window.__lb.meta")
        all_combos = combos(meta)
        for i in range(0, len(all_combos), a.batch):
            for snap in page.evaluate(SNAP_TABLE, all_combos[i:i + a.batch]):
                stats["combinations"] += 1
                s = snap["s"]
                n_missing_cells = 0
                for row in snap["rows"]:
                    stats["rows_checked"] += 1
                    key = (s["truth"], s["calls"], s["species"], s["axis"], s["stratum"], row["tool"], row["setting"])
                    want = expect.get(key)
                    cells = row["cells"]
                    tag = f"{key}"
                    if want is None:
                        c0 = cells[0]
                        if not (c0["missing"] == "results" and c0["span"] == 4 and c0["text"] == "— not run"):
                            failures.append(f"{tag}: no parquet row but page shows {c0}")
                        stats["missing_results_cells"] += 1
                        rest = cells[1:]
                    else:
                        shown = [c["text"] for c in cells[:4]]
                        exp = [want["fmax"], want["auprc"], want["median_iou_tp"]]
                        # Three decimals on the page: each value within half of the last
                        # digit (the page rounds halves up, Python's format rounds them to even).
                        bad = any(abs(float(t) - e) > 0.0005 + 1e-9 for t, e in zip(shown[:2], exp[:2]))
                        # A stored median IoU of 0 (no correct call longer than one residue)
                        # is shown as words, never as a number or a dash.
                        if exp[2] == 0:
                            bad |= cells[2]["none"] != "iou" or shown[2] != "no correct calls"
                            stats["iou_as_words"] = stats.get("iou_as_words", 0) + 1
                        else:
                            bad |= abs(float(shown[2]) - exp[2]) > 0.0005 + 1e-9
                        if bad or shown[3] != f"{want['n_truth_instances']:,}" or any(c["missing"] for c in cells[:4]):
                            failures.append(f"{tag}: page {shown} != parquet {exp + [want['n_truth_instances']]}")
                        stats["numbers_checked"] += 4
                        rest = cells[4:]
                    cw = cexp.get((row["tool"], row["setting"], s["species"]))
                    if cw is None:
                        kinds = [c["missing"] for c in rest]
                        if kinds != ["compute", "reported", "compute", "compute", "compute"]:
                            failures.append(f"{tag}: no compute row but cells {rest}")
                        stats["missing_compute_cells"] += 4
                        stats["missing_reported_cells"] += 1
                    else:
                        cpu = rest[0]["text"].split()[0]
                        if cw["n_completed_runs"] > 1 and f"{cw['n_completed_runs']} runs" not in rest[0]["text"]:
                            failures.append(f"{tag}: {cw['n_completed_runs']} runs but no range shown")
                        gpu_text = rest[3]["text"]
                        if cw["gpu_h_per_1000_queries"] > 0:
                            g = float(gpu_text.split()[0])
                            if abs(g - cw["gpu_h_per_1000_queries"]) > 0.006 * cw["gpu_h_per_1000_queries"]:
                                failures.append(f"{tag}: GPU {gpu_text} != {cw['gpu_h_per_1000_queries']}")
                        elif gpu_text != "none":
                            failures.append(f"{tag}: GPU {gpu_text} but parquet has none")
                        cost_shown = float(rest[4]["text"].lstrip("$"))
                        cost_want = cw["cpu_h_per_1000_queries"] * 0.044625 + cw["gpu_h_per_1000_queries"] * 1.006
                        if abs(cost_shown - cost_want) > 0.006 * cost_want + 1e-12:
                            failures.append(f"{tag}: cost {cost_shown} != {cost_want}")
                        ram = rest[2]["text"]
                        if abs(float(cpu) - cw["cpu_h_per_1000_queries"]) > 0.006 * cw["cpu_h_per_1000_queries"] + 1e-9:
                            failures.append(f"{tag}: CPU-h {cpu} != {cw['cpu_h_per_1000_queries']}")
                        if ram != f"{cw['peak_rss_gb']:.1f}":
                            failures.append(f"{tag}: RAM {ram} != {cw['peak_rss_gb']:.1f}")
                        if cw["cpu_h_reported"] is None and rest[1]["missing"] != "reported":
                            failures.append(f"{tag}: reported CPU-h shown though parquet has none")
                        if rest[1]["missing"]:
                            stats["missing_reported_cells"] += 1
                        stats["numbers_checked"] += 2
                    n_missing_cells += sum(1 for c in cells if c["missing"])
                stats["dashes"] += snap["dashes"]
                if snap["dashes"] != n_missing_cells:
                    failures.append(f"{s}: {snap['dashes']} dashes on the page but {n_missing_cells} missing cells")

        # ---- 1b. Figure 1, what was tested: its counts against the tables ----
        prov = json.loads((a.data / "provenance.json").read_text())
        real = res.filter(pl.col("species") != "all")
        mya = dict(real.select("species", "species_mya").unique().iter_rows())
        n_rel = len(mya)
        per_tool = dict(res.select("tool", "setting").unique().group_by("tool").len().iter_rows())
        want_text = [
            f"{prov['n_queries']:,} human proteins",
            f"searched by {len(per_tool)} tools at {sum(per_tool.values())} settings",
            f"against {n_rel} relatives",
            f"{int(min(mya.values()))} million years ago",
            f"up to {int(max(mya.values())):,} Mya",
            f"Graded against {res['truth_set'].n_unique()} sets",
        ]
        want_text += [f"({n} settings)" for n in per_tool.values() if n > 1]
        for tool in per_tool:
            k = real.filter(pl.col("tool") == tool)["species"].n_unique()
            name = meta["tools"][tool]["name"]
            if 0 < k < n_rel:
                want_text.append(f"{name} was run against {k} of the {n_rel}.")
            if k == 0:
                want_text.append(f"{name} searches no relative")
            # Every tool is named in step 2, with its count of settings when it has several.
            want_text.append(name + (f" ({per_tool[tool]} settings)" if per_tool[tool] > 1 else ""))
            mine = set(res.filter(pl.col("tool") == tool)["truth_set"].unique())
            if len(mine) < res["truth_set"].n_unique():
                listed = " and ".join(meta["truthNames"][x] for x in ("pfam", "pfamn", "swissprot") if x in mine)
                want_text.append(f"{name} is graded against {listed} only.")
            if comp.filter((pl.col("tool") == tool) & (pl.col("gpu_h") > 0)).height:
                want_text.append(f"{name} also uses GPU-hours")
        fig = " ".join(page.evaluate("document.getElementById('what-was-tested').textContent").split())
        # No tool beyond those with GPU-hours in the cost table is said to use a GPU.
        n_gpu = comp.filter(pl.col("gpu_h") > 0)["tool"].n_unique()
        fig_gpu = fig.count("also uses GPU-hours")
        if fig_gpu != n_gpu:
            failures.append(f"Figure 1: {fig_gpu} tools said to use GPU-hours, the cost table has {n_gpu}")
        # The same text is in the page's JSON copy.
        twin = " ".join(x["text"] for x in json.loads((a.site / "index.html.json").read_text(encoding="utf-8"))["text"])
        for w in want_text:
            if w not in twin:
                failures.append(f"index.html.json: Figure 1 text {w!r} is missing")
        for w in want_text:
            if w not in fig:
                failures.append(f"Figure 1: expected {w!r} from the tables, not on the page")
        stats["figure1_facts"] = len(want_text)
        for width, want_open in ((1280, True), (375, False)):
            page.set_viewport_size({"width": width, "height": 900})
            page.goto(base + "index.html")
            if page.evaluate("document.getElementById('tested-steps').open") != want_open:
                failures.append(f"Figure 1 at {width}px: steps should be {'open' if want_open else 'folded'}")
        page.set_viewport_size({"width": 1280, "height": 900})

        # ---- 2. score against cost ----
        page.goto(base + "cost.html")
        plot_combos = [dict(c, metric=m["id"]) for c in all_combos for m in meta["metrics"]]
        field = {"fmax": "fmax", "auprc": "auprc", "iou": "median_iou_tp"}
        for i in range(0, len(plot_combos), a.batch):
            for snap in page.evaluate(SNAP_PLOT, plot_combos[i:i + a.batch]):
                stats["plot_renders"] += 1
                s = snap["s"]
                want = set()
                for r in meta["rows"]:
                    k = (s["truth"], s["calls"], s["species"], s["axis"], s["stratum"], r["tool"], r["setting"])
                    if k in expect and (r["tool"], r["setting"], s["species"]) in cexp \
                            and expect[k][field[s["metric"]]] not in (None, 0.0 if s["metric"] == "iou" else None):
                        want.add(r["tool"] + "|" + r["setting"])
                got = set(snap["marks"])
                stats["markers_checked"] += len(got)
                if got != want or len(snap["marks"]) != len(got):
                    failures.append(f"plot {s}: markers {sorted(got ^ want)} differ from the rows with score and cost")

        # ---- 3. every page: links, errors, phone width ----
        pages = ["index.html", "cost.html", "coverage.html", "methods.html", "tools/index.html"] + \
            [f"tools/{t}.html" for t in sorted(meta["tools"])]
        files_ok = {str(q.relative_to(a.site)) for q in a.site.rglob("*") if q.is_file()}
        for width in (1280, 375):
            page.set_viewport_size({"width": width, "height": 900})
            for pg in pages:
                page.goto(base + pg)
                page.wait_for_load_state("networkidle")
                if not page.evaluate("document.body.textContent.includes(document.getElementById('source-commit').dataset.commit.slice(0,8))"):
                    failures.append(f"{pg}: source commit not printed")
                over = page.evaluate("document.documentElement.scrollWidth - window.innerWidth")
                if over > 0:
                    failures.append(f"{pg} at {width}px: page scrolls sideways by {over}px")
                if width == 1280:
                    for href in page.evaluate("[...document.querySelectorAll('a[href]')].map(a => a.getAttribute('href'))"):
                        u = urlparse(urljoin(base + pg, href))
                        if u.netloc != urlparse(base).netloc:
                            continue
                        path = u.path.lstrip("/") or "index.html"
                        if path not in files_ok:
                            failures.append(f"{pg}: broken link {href}")
        browser.close()
    httpd.shutdown()

    # ---- 4. every page has its JSON twin, naming the same source commit ----
    commit = json.loads((a.site / "data/SOURCE.json").read_text())["commit"]
    on_disk = sorted(str(q.relative_to(a.site)) for q in a.site.rglob("*.html"))
    if sorted(pages) != on_disk:
        failures.append(f"pages checked {sorted(set(pages) ^ set(on_disk))} differ from the .html files in the site")
    for pg in on_disk:
        jp = a.site / (pg + ".json")
        if not jp.exists():
            failures.append(f"{pg}: no {pg}.json")
            continue
        doc = json.loads(jp.read_text(encoding="utf-8"))
        if doc["source"]["commit"] != commit or not doc["text"]:
            failures.append(f"{pg}.json: wrong commit or no text")
        if doc["page"] != pg or not doc["title"]:
            failures.append(f"{pg}.json: page or title field wrong")
        if doc["data"] is None and pg != "methods.html":
            failures.append(f"{pg}.json: no data")
        name = pg.split("/")[-1]
        if f'href="{name}.json"' not in (a.site / pg).read_text(encoding="utf-8"):
            failures.append(f"{pg}: no link to {name}.json in the HTML")
    idx = json.loads((a.site / "index.html.json").read_text(encoding="utf-8"))["data"]
    if not idx.get("results") or not idx.get("compute"):
        failures.append("index.html.json: no results or compute")
    cost = json.loads((a.site / "cost.html.json").read_text(encoding="utf-8"))["data"]
    if cost["results"] != idx["results"] or cost["compute"] != idx["compute"]:
        failures.append("cost.html.json: rows differ from index.html.json")
    cov = json.loads((a.site / "coverage.html.json").read_text(encoding="utf-8"))
    if not any(t["tag"] in ("td", "th") for t in cov["text"]):
        failures.append("coverage.html.json: table cells missing from text")
    stats["json_pages"] = len(pages)
    failures += [f"console: {e}" for e in console_errors]

    print(json.dumps(stats, indent=1))
    if failures:
        print(f"{len(failures)} FAILURES")
        for f in failures[:60]:
            print("  " + f)
        return 1
    print("all checks passed")
    return 0


if __name__ == "__main__":
    sys.exit(main())
