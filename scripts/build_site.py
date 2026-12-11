#!/usr/bin/env python3
"""Build the static site in docs/ from the tables in data/.

Every number on every page comes from data/results.parquet or data/compute.parquet. A
filter combination with no row has no entry in the JSON the pages read, and the pages show
"—" with "not run" for it. Nothing is averaged, filled or estimated here except
cost_usd_est, whose formula and prices are printed beside it.
"""

import argparse
import html
import json
import math
import re
import sys
from pathlib import Path

import markdown
import polars as pl

sys.path.insert(0, str(Path(__file__).resolve().parent))
from tools import KINDS, SPECIES, TOOLS  # noqa: E402

SITE = "Protein annotation leaderboard"
REPO = "seanome/protein-function-annotation-leaderboard"

# Default prices for cost_usd_est. Both from AWS's public on-demand price list for
# US East (N. Virginia), Linux, read 2026-10-15 from the file the price page loads
# (publication date 2026-10-12): c7i.large $0.08925 per hour for 2 vCPU, and g5.xlarge
# $1.006 per hour for 1 NVIDIA A10G GPU.
PRICE_PAGE = "https://aws.amazon.com/ec2/pricing/on-demand/"
PRICE_FILE = (
    "https://b0.p.awsstatic.com/pricing/2.0/meteredUnitMaps/ec2/USD/current/"
    "ec2-ondemand-without-sec-sel/US%20East%20(N.%20Virginia)/Linux/index.json"
)
R_CPU = 0.08925 / 2
R_GPU = 1.006

TRUTH = {"swissprot": "Swiss-Prot features", "pfam": "Pfam", "pfamn": "Pfam-N"}
TRUTH_ORDER = ("pfam", "pfamn", "swissprot")
DEFAULTS = {
    "truth": "pfam", "calls": "raw", "species": "zebrafish", "axis": "all",
    "stratum": "all", "metric": "fmax", "sort": "fmax", "dir": "desc",
    "r_cpu": R_CPU, "r_gpu": R_GPU,
}
DEFAULT_WORDS = "Pfam truth set, raw calls, zebrafish (430 Mya) as the relative searched"
# A stratum enters a card's comparisons and questions only with at least this many true
# instances; below it one or two calls swing Fmax from 0 to 1.
MIN_N = 30
# Of the 998 query proteins, 964 are encoded on chromosome 6. No table in data/ holds this
# split; it is typed here from the source run and the build stops if the query count changes.
N_QUERIES_TYPED, N_CHR6 = 998, 964

IDENTITY = [("0-20%", "0–20%"), ("20-30%", "20–30%"), ("30-40%", "30–40%"),
            ("40-60%", "40–60%"), ("60-100%", "60–100%"),
            ("no_homolog", "no same-family domain")]
LENGTH_SHORT = [("1", "1 aa"), ("2-15", "2–15 aa"), ("16-30", "16–30 aa"), ("31-60", "31–60 aa")]
LENGTH_DOMAIN = [("61-120", "61–120 aa"), ("121-250", "121–250 aa"), ("251+", "251 aa or more")]
PLDDT = [("0-50", "0–50"), ("50-70", "50–70"), ("70-90", "70–90"), ("90-100", "90–100")]
FEATURES = {
    "ACT_SITE": "active site residue", "BINDING": "binding site residue",
    "COILED": "coiled coil", "DNA_BIND": "DNA-binding region", "DOMAIN": "domain",
    "INTRAMEM": "region inside the membrane that does not cross it", "MOTIF": "short motif",
    "REGION": "region of interest", "REPEAT": "repeat", "SITE": "other single-residue site",
    "TRANSMEM": "membrane-spanning segment", "ZN_FING": "zinc finger",
}
SPECIES_GROUPS = [
    ("mammals", ["ptroglodytes", "rnorvegicus", "clupus", "btaurus", "mouse", "mdomestica"]),
    ("other vertebrates", ["chicken", "xtropicalis", "zebrafish"]),
    ("invertebrates", ["ciona", "fly", "worm"]),
    ("fungus, plant, bacterium", ["yeast", "arabidopsis", "ecoli"]),
    ("no relative", ["all"]),
]
# What the setting names mean. kmerseek alphabets are listed in the kmerseek README
# (seanome/kmerseek), with their residue groups.
ALPHABETS = {
    "protein20": "the 20 amino acids, not reduced",
    "gbmr4": "4 letters: ADKERNTSQ, YFLIVMCWH, G, P (Solis and Rackovsky 2000)",
    "wwmj5": "5 letters: CMFILVWY, ATH, GP, DE, SNQRK (Wang and Wang 1999)",
    "hp_thomas_dill2": "2 letters, hydrophobic ACFILMVWY and polar DEGHKNPQRST (Thomas and Dill 1996)",
}
SETTING_WORDS = {
    ("hmmer3_phmmer", "default"): "phmmer's default options, E-value cutoff 10",
    ("hmmer3_jackhmmer", "n3"): "three rounds of search (-N 3)",
    ("mmseqs2_seqseq", "s7"): "sensitivity 7 (-s 7), one round",
    ("mmseqs2_iterative", "s7"): "sensitivity 7 (-s 7), three rounds",
    ("hhblits", "single_seq"): "profiles built from single proteins, no family database",
    ("foldseek", "3di_aa"): "3Di shape letters and amino acids together",
    ("prostt5", "3di_from_seq"): "3Di letters predicted from sequence by ProstT5",
    ("hmmscan", "direct"): "scans Pfam's models; no relative searched",
}


def setting_words(tool: str, setting: str) -> str:
    if (tool, setting) in SETTING_WORDS:
        return SETTING_WORDS[(tool, setting)]
    m = re.fullmatch(r"(.+)_k(\d+)_lc(False|True)", setting)
    if tool == "kmerseek" and m:
        lc = "low-complexity k-mers kept" if m[3] == "False" else "low-complexity k-mers removed"
        return f"alphabet {m[1]} ({ALPHABETS.get(m[1], 'see the kmerseek README')}), k = {m[2]}, {lc}"
    return setting


# Marker shape for each kmerseek alphabet on Figure 2 (the cost page); other tools take theirs from TOOLS.
KMERSEEK_SHAPES = {"protein20": "circle", "gbmr4": "square", "wwmj5": "triangle",
                   "hp_thomas_dill2": "diamond"}

METRICS = [
    {"id": "fmax", "label": "Fmax", "field": "fmax"},
    {"id": "auprc", "label": "AUPRC", "field": "auprc"},
    {"id": "iou", "label": "Median IoU", "field": "iou"},
]
STRATUM_WORDS = {
    "identity": dict(IDENTITY),
    "feature_length_bin": dict(LENGTH_SHORT + LENGTH_DOMAIN + [("whole_protein", "whole protein")]),
    "plddt": dict(PLDDT),
    "feature_type": {k: f"{k} ({v})" for k, v in FEATURES.items()},
}
AXIS_WORDS = {
    "identity": "identity to the closest same-family domain in the relative",
    "feature_length_bin": "length of the annotated region",
    "plddt": "AlphaFold confidence (mean pLDDT) of the human protein",
    "feature_type": "Swiss-Prot feature type",
}


def esc(x) -> str:
    return html.escape(str(x), quote=True)


def chiprows(species_mya: dict) -> list[dict]:
    def c(v, label, title=None):
        d = {"value": v, "label": label}
        if title:
            d["title"] = title
        return d

    return [
        {"id": "truth", "kind": "plain", "label": "Truth set",
         "help": "the known annotations calls are graded against. Pfam: protein domain "
                 "families. Pfam-N: regions a deep-learning model added where Pfam's own "
                 "models found nothing. Swiss-Prot features: 12 kinds of curated feature, "
                 "such as active sites and membrane-spanning segments",
         "groups": [{"chips": [c("swissprot", "Swiss-Prot features", "curated features from Swiss-Prot entries"),
                               c("pfam", "Pfam", "Pfam-A domain families"),
                               c("pfamn", "Pfam-N", "regions added by a deep-learning model where Pfam-A's models found nothing (Pfam 35.0)")]}]},
        {"id": "calls", "kind": "plain", "label": "Dedup or raw",
         "help": "raw keeps every call; dedup merges calls of one family that overlap on the "
                 "same protein, so one domain hit by many relatives' proteins counts once",
         "groups": [{"chips": [c("raw", "raw"), c("dedup", "dedup")]}]},
        {"id": "species", "kind": "plain", "label": "Nearest reviewed relative: time since split",
         "help": "the species whose annotated proteome is searched and whose annotations are "
                 "copied onto the human proteins; the number is how many million years (Mya) "
                 "ago its line split from ours",
         "groups": [{"label": g, "chips": [
             c(s, SPECIES[s] if s == "all" else f"{SPECIES[s]} {int(species_mya[s])}")
             for s in members]} for g, members in SPECIES_GROUPS]},
        {"id": "identity", "kind": "stratum", "axis": "identity",
         "label": "Nearest reviewed relative: % identity",
         "help": "% identity of each human domain to the closest domain of the same family "
                 "in that relative",
         "groups": [{"chips": [c("all", "any")] + [c(v, w) for v, w in IDENTITY]}]},
        {"id": "length", "kind": "stratum", "axis": "feature_length_bin",
         "label": "Region type and length",
         "help": "length of the annotated region the call must find",
         "groups": [{"chips": [c("all", "any")]},
                    {"label": "short feature, 60 aa or less",
                     "chips": [c(v, w) for v, w in LENGTH_SHORT]},
                    {"label": "folded domain, 61 aa or more",
                     "chips": [c(v, w) for v, w in LENGTH_DOMAIN]},
                    {"chips": [c("whole_protein", "whole protein")]}]},
        {"id": "plddt", "kind": "stratum", "axis": "plddt", "label": "Disorder",
         "help": "mean AlphaFold confidence (pLDDT, 0–100) of the human protein; "
                 "low values mean disordered or unknown shape",
         "groups": [{"chips": [c("all", "any")] + [c(v, w) for v, w in PLDDT]}]},
        {"id": "ftype", "kind": "stratum", "axis": "feature_type", "label": "Feature type",
         "help": "Swiss-Prot feature key; only the Swiss-Prot truth set has these",
         "groups": [{"chips": [c("all", "any")] + [c(k, k, v) for k, v in FEATURES.items()]}]},
    ]


def mark_empty(rows: list[dict], res: pl.DataFrame) -> list[dict]:
    """Flag stratum chips that no row of the results table has, for any tool or filter."""
    present = {(a, v) for a, v in res.select("stratum_axis", "stratum").unique().iter_rows()}
    for row in rows:
        if row["kind"] != "stratum":
            continue
        for g in row["groups"]:
            for c in g["chips"]:
                if c["value"] != "all" and (row["axis"], c["value"]) not in present:
                    c["empty"] = True
    return rows


def layout(title: str, page: str, body: str, src: dict, depth: int = 0,
           head: str = "", description: str = "") -> str:
    up = "../" * depth
    nav = [("index.html", "Leaderboard", "leaderboard"), ("cost.html", "Score against cost", "cost"),
           ("tools/index.html", "Tool cards", "tools"), ("coverage.html", "Coverage", "coverage"),
           ("methods.html", "Methods", "methods")]
    links = "".join(
        f'<a href="{up}{h}"{" data-keep-filters" if p in ("leaderboard", "cost") else ""}'
        f'{" aria-current=\"page\"" if p == page else ""}>{t}</a>' for h, t, p in nav)
    commit = src["commit"]
    src_line = (
        f'Numbers from <a href="https://github.com/{src["repo"]}/tree/{commit}/{src["path"]}">'
        f'{src["repo"]}</a> at commit <a class="mono" href="https://github.com/{src["repo"]}/commit/{commit}">'
        f'{commit[:8]}</a> (<span class="mono">{src["path"]}</span>), copied {src["copied_at"][:10]}.'
    )
    return f"""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>{esc(title)}</title>
<meta name="description" content="{esc(description)}">
<link rel="preconnect" href="https://fonts.googleapis.com">
<link rel="preconnect" href="https://fonts.gstatic.com" crossorigin>
<link rel="stylesheet" href="https://fonts.googleapis.com/css2?family=Fraunces:opsz,wght@9..144,600&family=Source+Sans+3:wght@400;600;700&display=swap">
<link rel="stylesheet" href="{up}assets/site.css">
<link rel="icon" href="{up}assets/favicon.svg" type="image/svg+xml">
{head}
</head>
<body data-page="{page}">
<header class="site"><div class="wrap">
<a class="brand" href="{up}index.html">{SITE}</a>
<nav class="site" aria-label="Pages">{links}</nav>
</div></header>
<main class="wrap">
<p class="source" id="source-commit" data-commit="{commit}">{src_line}</p>
{body}
</main>
<footer class="site"><div class="wrap">
<p>{src_line}</p>
<p>Site source: <a href="https://github.com/{REPO}">{REPO}</a>. Code font: Fantasque Sans Mono 1.8.0 (SIL Open Font License).</p>
</div></footer>
</body>
</html>
"""


def legend_kinds(tools_used: set[str]) -> str:
    items = []
    for kind, k in KINDS.items():
        names = [TOOLS[t]["name"] for t in TOOLS if TOOLS[t]["kind"] == kind and t in tools_used]
        if names:
            items.append(f'<span class="item"><span class="kind k-{kind}" aria-hidden="true"></span>'
                         f'{esc(k["label"])}: {esc(", ".join(names))}</span>')
    return '<div class="legend" aria-label="Colour key">' + "".join(items) + "</div>"


def svg_marker(shape: str, color: str, filled: bool = True) -> str:
    fill = color if filled else "var(--surface)"
    if shape == "square":
        m = f'<rect x="3" y="3" width="10" height="10" fill="{fill}" stroke="{color}" stroke-width="1.6"/>'
    elif shape == "diamond":
        m = f'<path d="M8,1.5 L14.5,8 L8,14.5 L1.5,8 Z" fill="{fill}" stroke="{color}" stroke-width="1.6"/>'
    elif shape == "triangle":
        m = f'<path d="M8,2 L14,13 L2,13 Z" fill="{fill}" stroke="{color}" stroke-width="1.6"/>'
    else:
        m = f'<circle cx="8" cy="8" r="5.5" fill="{fill}" stroke="{color}" stroke-width="1.6"/>'
    return f'<svg width="16" height="16" viewBox="0 0 16 16" aria-hidden="true">{m}</svg>'


# --------------------------------------------------------------------------- data

def load(data: Path):
    res = pl.read_parquet(data / "results.parquet").with_columns(
        pl.when(pl.col("dedup")).then(pl.lit("dedup")).otherwise(pl.lit("raw")).alias("calls"))
    comp = pl.read_parquet(data / "compute.parquet")
    src = json.loads((data / "SOURCE.json").read_text())
    prov = json.loads((data / "provenance.json").read_text())
    cov = (data / "coverage.md").read_text()
    return res, comp, src, prov, cov


def row_order(res: pl.DataFrame) -> list[dict]:
    kinds = list(KINDS)
    pairs = res.select("tool", "setting").unique().to_dicts()
    pairs.sort(key=lambda r: (kinds.index(TOOLS[r["tool"]]["kind"]), list(TOOLS).index(r["tool"]),
                              r["setting"]))
    out = []
    for i, p in enumerate(pairs):
        alpha = re.fullmatch(r"(.+)_k\d+_lc(?:False|True)", p["setting"])
        shape = KMERSEEK_SHAPES.get(alpha[1], "circle") if p["tool"] == "kmerseek" and alpha else TOOLS[p["tool"]]["shape"]
        out.append(dict(p, order=i, words=setting_words(p["tool"], p["setting"]), shape=shape))
    return out


def results_json(res: pl.DataFrame) -> dict:
    out: dict[str, dict] = {}
    for r in res.iter_rows(named=True):
        key = "|".join([r["truth_set"], r["calls"], r["species"], r["stratum_axis"], r["stratum"]])
        k2 = f'{r["tool"]}|{r["setting"]}'
        if k2 in out.setdefault(key, {}):
            raise SystemExit(f"two rows for {key} {k2}")
        out[key][k2] = [r["fmax"], r["auprc"], r["median_iou_tp"], r["n_truth_instances"], r["n_tp_calls"]]
    return out


def compute_json(comp: pl.DataFrame) -> dict:
    out = {}
    for r in comp.iter_rows(named=True):
        rep = r["cpu_h_reported"]
        out[f'{r["tool"]}|{r["setting"]}|{r["species"]}'] = {
            "cpu_h_per_1000": r["cpu_h_per_1000_queries"],
            "cpu_h_reported_per_1000": None if rep is None else rep * 1000 / r["n_queries"],
            "peak_rss_gb": r["peak_rss_gb"],
            "gpu": r["gpu"],
            "gpu_h_per_1000": r["gpu_h_per_1000_queries"],
            "hardware": r["hardware"],
            "n_runs": r["n_completed_runs"],
            "cpu_min": r["cpu_h_per_1000_queries_min"],
            "cpu_max": r["cpu_h_per_1000_queries_max"],
        }
    return out


# ----------------------------------------------------------- diagram: what was tested

def _ico(inner: str, cls: str = "", size: int = 26) -> str:
    return (f'<svg class="ico {cls}" width="{size}" height="{size}" viewBox="0 0 24 24" fill="none" '
            f'stroke="currentColor" stroke-width="1.6" stroke-linecap="round" stroke-linejoin="round" '
            f'aria-hidden="true">{inner}</svg>')


_SOLID = 'fill="currentColor" stroke="none"'
ICONS = {
    "person": '<circle cx="12" cy="6.5" r="3.4"/><path d="M5 21.5c0-5.5 2.8-8.5 7-8.5s7 3 7 8.5"/>',
    # One icon per kind of method; it takes the kind's colour.
    "letters": f'<text x="12" y="16.4" text-anchor="middle" font-size="11.5" font-weight="700" '
               f'font-family="Fantasque Sans Mono,ui-monospace,monospace" {_SOLID}>ACD</text>',
    "profiles": f'<g {_SOLID}><rect x="2.5" y="5" width="4" height="15"/><rect x="7.7" y="13" width="4" height="7"/>'
                f'<rect x="12.9" y="9" width="4" height="11"/><rect x="18.1" y="3" width="4" height="17"/></g>',
    "shapes": '<path d="M2 12c1.7-9 3.3-9 5 0s3.3 9 5 0 3.3-9 5 0 3.3 9 5 0" stroke-width="2.2"/>',
    "kmers": f'<g {_SOLID}><rect x="2" y="4.5" width="13" height="3.6" rx="1"/>'
             f'<rect x="5.5" y="10.2" width="13" height="3.6" rx="1"/>'
             f'<rect x="9" y="15.9" width="13" height="3.6" rx="1"/></g>',
    "models": '<rect x="4.5" y="2.5" width="15" height="19" rx="1.8"/><path d="M8 8h8M8 12h8M8 16h5"/>',
    "mammals": '<path d="M7 18.5h9.5c3.3 0 5.5-1.6 5.5-3.3 0-.9-1.1-1.5-2.3-2.1-1.6-.9-3.2-2.6-6.2-2.6C9 10.5 7 13.5 7 18.5z"/>'
               '<circle cx="14.6" cy="9.3" r="2.3"/><path d="M7 18.5H4.5c-3 0-3-4 0-4"/>'
               f'<circle cx="18.2" cy="13.6" r=".9" {_SOLID}/>',
    "other vertebrates": '<path d="M2.5 12c3.5-5.5 10-5.5 13.5 0-3.5 5.5-10 5.5-13.5 0z"/><path d="M16 12l5.5-4.5v9z"/>'
                         f'<circle cx="6.5" cy="11" r=".9" {_SOLID}/>',
    "invertebrates": '<ellipse cx="12" cy="14.5" rx="2.4" ry="5.5"/><circle cx="12" cy="6.8" r="2"/>'
                     '<ellipse cx="6.3" cy="12" rx="5" ry="2.2" transform="rotate(-32 6.3 12)"/>'
                     '<ellipse cx="17.7" cy="12" rx="5" ry="2.2" transform="rotate(32 17.7 12)"/>',
    "yeast": '<circle cx="10" cy="14" r="6.5"/><circle cx="18" cy="6.8" r="3.2"/>',
    "arabidopsis": '<path d="M12 21.5V12"/><path d="M12 14c-5.5 0-8-2.5-8-7 5 0 8 2.5 8 7z"/>'
                   '<path d="M12 11.5c0-4 2.5-7 8-7 0 4.5-3 7-8 7z"/>',
    "ecoli": '<rect x="2.5" y="8" width="13" height="8" rx="4"/><path d="M15.5 12c1.5-2.5 2.5 2.5 4 0s1.8 1.5 2.5 0"/>',
    "check": '<circle cx="12" cy="12" r="9.2"/><path d="M7.5 12.4l3.1 3.1 6-7"/>',
    "clock": '<circle cx="12" cy="12" r="9.2"/><path d="M12 6.8V12l3.6 2.2"/>',
}

# Proteins are a line with a box for a known annotation; a tool's call is an outlined bar
# under the line. The key above the steps shows both marks.
COPY_SVG = """<svg class="prot" viewBox="0 0 220 92" role="img"
aria-label="An annotated region on the relative's protein is copied onto the matching stretch of the human protein as a call">
<text x="2" y="10">relative's protein</text>
<line x1="2" y1="24" x2="218" y2="24"/><rect class="known" x="72" y="17" width="70" height="14" rx="2"/>
<path class="arrow" d="M107 35v17"/><path class="head" d="M102.5 50l4.5 6 4.5-6z"/>
<text x="116" y="49">copied</text>
<text x="2" y="66">human protein</text>
<line x1="2" y1="77" x2="218" y2="77"/><rect class="call" x="86" y="82" width="70" height="8" rx="2"/>
</svg>"""
GRADE_SVG = """<svg class="prot" viewBox="0 0 220 46" role="img"
aria-label="A call that overlaps most of the human protein's own known annotation">
<text x="2" y="10">human protein</text>
<line x1="2" y1="24" x2="218" y2="24"/><rect class="known" x="72" y="17" width="70" height="14" rx="2"/>
<rect class="call" x="86" y="36" width="70" height="8" rx="2"/>
</svg>"""


def diagram_tested(n_queries: int, tools_used: set[str], n_settings: dict, species_mya: dict,
                   n_relatives: dict, truth_sets: dict, gpu_tools: set[str]) -> str:
    """The run in five steps, drawn. Counts come from the tables, except the chromosome 6
    split (N_CHR6), which no table holds."""
    if n_queries != N_QUERIES_TYPED:
        raise SystemExit(f"Figure 1: the chromosome 6 split ({N_CHR6}) is typed in for {N_QUERIES_TYPED} "
                         f"queries, but the tables have {n_queries}. Update N_QUERIES_TYPED and N_CHR6.")
    used = [t for t in TOOLS if t in tools_used]
    kinds = []
    for kind, k in KINDS.items():
        names = []
        for t in used:
            if TOOLS[t]["kind"] == kind:
                n = n_settings[t]
                names.append(TOOLS[t]["name"] + (f" ({n} settings)" if n > 1 else ""))
        if names:
            kinds.append(f'<li>{_ico(ICONS[kind], f"c-{kind}")}<span><b>{esc(", ".join(names))}:</b><br>'
                         f'{esc(k["label"])}</span></li>')
    # Relatives: a count for each animal group, then the fungus, plant and bacterium by name.
    groups = dict(SPECIES_GROUPS)
    counted, named = ("mammals", "other vertebrates", "invertebrates"), "fungus, plant, bacterium"
    gone = [g for g in (*counted, named) if g not in groups]
    if gone:
        raise SystemExit(f"Figure 1: SPECIES_GROUPS no longer has the group(s) {gone}; update diagram_tested().")
    rel = [(g, f"{len(groups[g])} {g}") for g in counted] + [(s, SPECIES[s]) for s in groups[named]]
    drawn = {s for g in groups if g != "no relative" for s in groups[g]}
    if drawn != set(species_mya):
        raise SystemExit(f"Figure 1: SPECIES_GROUPS and the tables disagree on the relatives: "
                         f"{sorted(drawn ^ set(species_mya))}")
    no_icon = [i for i, _ in rel if i not in ICONS]
    if no_icon:
        raise SystemExit(f"Figure 1: no icon in ICONS for {no_icon}")
    relatives = "".join(f'<li>{_ico(ICONS[i])}<span>{esc(w)}</span></li>' for i, w in rel)
    near = min(species_mya, key=species_mya.get)
    far = max(species_mya, key=species_mya.get)
    truths = ", ".join(TRUTH[t] for t in TRUTH_ORDER)
    # Exceptions, each read from the tables: a tool run against fewer relatives than the
    # rest, a tool that searches no relative, and a tool graded against fewer truth sets.
    n_rel = len(species_mya)
    fewer = "".join(f" {TOOLS[t]['name']} was run against {n_relatives[t]} of the {n_rel}."
                    for t in used if 0 < n_relatives[t] < n_rel)
    no_rel = "".join(f" {TOOLS[t]['name']} searches no relative"
                     + ("; it scans Pfam's family models." if TOOLS[t]["kind"] == "models" else ".")
                     for t in used if n_relatives[t] == 0)
    part = "".join(f" {TOOLS[t]['name']} is graded against "
                   f"{' and '.join(TRUTH[x] for x in TRUTH_ORDER if x in truth_sets[t])} only."
                   for t in used if truth_sets[t] != set(TRUTH))
    # Tools with GPU-hours in the cost table. ProstT5's are for predicting 3Di letters (Methods).
    gpu = "".join(f" {TOOLS[t]['name']} also uses GPU-hours"
                  + (", to predict 3Di letters before its search." if t == "prostt5" else ".")
                  for t in used if t in gpu_tools)
    summary = f"{n_queries:,} human proteins, {len(used)} tools, {n_rel} relatives"
    return f"""<figure class="tested" id="what-was-tested">
<figcaption><b>Figure 1.</b> What was tested, in five steps.</figcaption>
<details open id="tested-steps"><summary>{esc(summary)}</summary>
<p class="legend" aria-label="Key to the marks in Figure 1">
<span class="item"><svg class="prot key" viewBox="0 0 44 14" aria-hidden="true"><line x1="1" y1="7" x2="43" y2="7"/></svg> a protein</span>
<span class="item"><svg class="prot key" viewBox="0 0 30 14" aria-hidden="true"><rect class="known" x="1" y="1" width="28" height="12" rx="2"/></svg>
a known domain or feature (an annotation)</span>
<span class="item"><svg class="prot key" viewBox="0 0 30 14" aria-hidden="true"><rect class="call" x="1" y="3" width="28" height="8" rx="2"/></svg>
a call: where a tool says that annotation is</span>
<span class="item"><span class="kind k-letters" aria-hidden="true"></span><span class="kind k-profiles" aria-hidden="true"></span><span
class="kind k-shapes" aria-hidden="true"></span><span class="kind k-kmers" aria-hidden="true"></span><span class="kind k-models" aria-hidden="true"></span>
colour: what a tool compares, named in step 2</span>
</p>
<ol class="steps">
<li><p class="st"><span class="n">1</span> {n_queries:,} human proteins</p>
<div class="big">{_ico(ICONS["person"], size=40)}<svg class="prot" viewBox="0 0 110 20" aria-hidden="true"><line x1="2" y1="10" x2="108" y2="10"/><rect
class="known" x="22" y="4" width="30" height="12" rx="2"/><rect class="known" x="68" y="4" width="20" height="12" rx="2"/></svg></div>
<p>The queries. {N_CHR6} are encoded on chromosome 6; the other {n_queries - N_CHR6} are immune proteins.</p></li>
<li><p class="st"><span class="n">2</span> searched by {len(tools_used)} tools at {sum(n_settings.values())} settings</p>
<ul class="icons">{"".join(kinds)}</ul></li>
<li><p class="st"><span class="n">3</span> against {len(species_mya)} relatives, one at a time</p>
<ul class="icons tight">{relatives}</ul>
<p>Each search is against the proteome of one relative. The relatives' lines split from ours
{int(species_mya[near])} million years ago (Mya) for {esc(SPECIES[near])}, up to {int(species_mya[far]):,} Mya for
{esc(SPECIES[far])}.{esc(fewer)}{esc(no_rel)}</p></li>
<li><p class="st"><span class="n">4</span> the relative's annotation is copied</p>
{COPY_SVG}
<p>When a tool matches a stretch of a human protein to at least half of an annotation on the
relative's protein, that stretch becomes a call with the annotation's name.</p></li>
<li><p class="st"><span class="n">5</span> calls are graded, searches are timed</p>
{GRADE_SVG}
<p>A call is correct when the human protein has that annotation and the two overlap: residues
they share ÷ residues either covers, at least 0.5. A call on a single-residue site is correct when it
covers the residue.</p>
<ul class="icons"><li>{_ico(ICONS["check"])}<span>Graded against {len(TRUTH)} sets of known annotations (truth sets): {esc(truths)}.{esc(part)}
Scores: Fmax, AUPRC, median IoU.</span></li>
<li>{_ico(ICONS["clock"])}<span>Cost of each search: CPU-hours and peak memory.{esc(gpu)}</span></li></ul></li>
</ol>
</details>
<script>(function () {{
  // Below 1080 px the steps stack in one column, so they start folded; the summary line opens them.
  var d = document.getElementById("tested-steps"), q = window.matchMedia("(max-width:1080px)");
  function fold() {{ d.open = !q.matches; }}
  fold(); q.addEventListener("change", fold);
  window.addEventListener("beforeprint", function () {{ d.open = true; }});
  window.addEventListener("afterprint", fold);
}})();</script>
</figure>"""



# --------------------------------------------------------------------------- pages

def page_leaderboard(meta_json: str, src: dict, n_queries: int, tools_used: set[str], dd: dict,
                     tested: str) -> str:
    body = f"""
<h1>{SITE}</h1>
{tested}
<p class="lede">Which tool finds the known domains and features of a protein, and what does it
cost? Each row is one tool at one setting. It searched {n_queries:,} human proteins against the
proteome of one relative and copied the relative's annotations onto them. The scores say how many
of the human proteins' known annotations it put in the right place. The queries are human proteins,
964 of them from chromosome 6; how the ranking holds for queries from other species is not
measured.</p>
<details class="prose"><summary>How to choose between Fmax and AUPRC, and raw against dedup</summary>
<p>Fmax is the score at the single best cutoff on the tool's own score, protein by protein: use it
when you will keep every call above one cutoff. AUPRC sums precision over every cutoff, counting
each call: use it when you will rank calls and read down the list. The two can rank tools in
opposite orders, because AUPRC pools every call of every protein while Fmax averages protein by
protein. A domain reported many times counts against both. Dedup merges those copies; for phmmer against zebrafish (Pfam) it moves Fmax from
{dd['raw_fmax']:.3f} to {dd['dedup_fmax']:.3f} and AUPRC from {dd['raw_auprc']:.3f} to
{dd['dedup_auprc']:.3f}. Definitions: <a href="methods.html">Methods</a>.</p></details>
<form class="filters" id="filters-form" onsubmit="return false" aria-label="Filters">
<div id="filters"></div>
<p class="axisnote">The benchmark split the proteins along one of the last four rows at a time,
so picking a value in one of them sets the other three back to "any".</p>
</form>
<div class="prices" aria-label="Prices used for the cost column">
<label>r_cpu, USD per CPU-hour <input id="r_cpu" type="number" min="0" step="0.001" inputmode="decimal"></label>
<label>r_gpu, USD per GPU-hour <input id="r_gpu" type="number" min="0" step="0.01" inputmode="decimal"></label>
<span class="muted">Default prices are AWS on-demand rates for US East (N. Virginia), Linux, read
2026-10-15 from the <a href="{PRICE_PAGE}">EC2 on-demand price page</a> (<a href="{PRICE_FILE}">its
price file</a>). CPU: a c7i.large costs $0.08925 per hour for 2 vCPU, so $0.044625 per CPU-hour.
GPU: a g5.xlarge with one NVIDIA A10G costs $1.006 per hour.</span>
</div>
<figure>
<figcaption><b>Table 1.</b> Tools ranked under the filters above: <span id="filterline"></span>
Fmax is the best balance of precision and recall at any one score cutoff; AUPRC is precision
summed over all cutoffs. Both run from 0 to 1, and higher is better. Median IoU is how well a
correct call's ends match the true region: the overlap divided by the combined span, 1 for a
perfect match. Click a column name to sort; rows with no value always sort last.
<span id="count"></span> On a narrow screen, scroll the table sideways; the tool name stays in
place.</figcaption>
<div class="legend" aria-label="Key to the marks in Table 1">
<span class="item"><span class="prov measured">measured</span> measured by us on Stanford's Sherlock
cluster, from the run's own task records</span>
<span class="item"><span class="prov reported">reported</span> reported by the tool's submitter, on the
hardware they name (none yet)</span>
<span class="item">— not run: no row in the results table for these filters</span>
<span class="item">— not measured: the search ran, but no task record holds its cost</span>
<span class="item"><i>no correct calls</i>: a median IoU needs at least one correct call on a region
longer than one residue</span>
<span class="item"><span class="tag">needs AlphaFold model</span> <span class="tag">needs GPU</span>
what the tool needs besides the sequence</span>
<span class="item"><span class="tag warn">graded on its own models</span> hmmscan under the Pfam truth
set: Pfam's domains are defined by the models hmmscan runs, so read its row as an upper limit</span>
<span class="item"><span class="muted">(range, n runs)</span> some searches completed more than once;
the first number is the newest run</span>
</div>
{legend_kinds(tools_used)}
<div class="tablebox"><table class="lb" id="lb"><thead><tr></tr></thead><tbody></tbody></table></div>
</figure>
<p class="prose muted">cost_usd_est = CPU-hours × r_cpu + GPU-hours × r_gpu, per 1,000 queries. CPU-hours
count the search alone, not building the relative's database. The only GPU use is ProstT5's step
that predicts 3Di shape letters for the queries; its GPU-hours are in the GPU column and in the
cost. Setting names, decoded: hover a setting, or see the tool's card. Definitions and worked
examples: <a href="methods.html">Methods</a>.</p>
<script type="application/json" id="lb-data">{meta_json}</script>
<script src="assets/app.js"></script>
"""
    return layout(SITE, "leaderboard", body, src,
                  description="Protein annotation tools ranked by Fmax, AUPRC and boundary accuracy, with measured cost.")


def page_cost(meta_json: str, src: dict, n_queries: int, tools_used: set[str]) -> str:
    legend = []
    for kind, k in KINDS.items():
        for t, info in TOOLS.items():
            if info["kind"] != kind or t not in tools_used:
                continue
            if t == "kmerseek":
                for alpha, shape in KMERSEEK_SHAPES.items():
                    legend.append(f'<span class="item">{svg_marker(shape, k["color"])}kmerseek, {esc(alpha)}</span>')
            else:
                legend.append(f'<span class="item">{svg_marker(info["shape"], k["color"])}{esc(info["name"])}</span>')
    body = f"""
<h1>Score against cost</h1>
<p class="lede">The same tools and filters as the leaderboard, drawn as score against CPU time.
The line joins the tools that no other tool beats on both: none is both cheaper and better.
Colour is the kind of method; within a kind, marker shape is the tool, and for kmerseek the
alphabet. Peak memory is not on this figure; it is in Table 1. Figure 1, a diagram of what was
tested, is on the <a href="index.html#what-was-tested">leaderboard page</a>.</p>
<form class="filters" onsubmit="return false" aria-label="Filters"><div id="filters"></div>
<p class="axisnote">The benchmark split the proteins along one of the last four rows at a time,
so picking a value in one of them sets the other three back to "any".</p></form>
<div class="metricpick" role="group" aria-label="Score on the vertical axis">
<span>Score on the vertical axis:</span>
<button type="button" class="chip" data-metric="fmax">Fmax</button>
<button type="button" class="chip" data-metric="auprc">AUPRC</button>
<button type="button" class="chip" data-metric="iou">Median IoU</button>
</div>
<figure>
<figcaption><b>Figure 2.</b> Score against CPU-hours per 1,000 queries, one marker per tool and
setting: <span id="filterline"></span> Right is more expensive, up is better. Each step along the
horizontal axis is ten times more CPU time than the last. Hover or focus a marker to see its row;
click it to open the tool's card.</figcaption>
<div class="legend" aria-label="Key to Figure 2">
{"".join(legend)}
<span class="item"><svg width="28" height="10" aria-hidden="true"><line x1="1" y1="5" x2="27" y2="5" stroke="var(--ink)" stroke-width="1.6"/></svg>
no other tool is both cheaper and better</span>
<span class="item">{svg_marker("circle", "var(--ink)")} filled: cost measured on Sherlock</span>
<span class="item">{svg_marker("circle", "var(--ink)", False)} open: cost reported by a submitter (none yet)</span>
</div>
<div class="plotbox" id="plot"></div>
</figure>
<p id="notplotted" class="prose muted"></p>
<script type="application/json" id="lb-data">{meta_json}</script>
<script src="assets/app.js"></script>
"""
    return layout("Score against cost", "cost", body, src,
                  description="Fmax, AUPRC or median IoU against measured CPU-hours per 1,000 queries.")


def fnum(x, d=3):
    return f"{x:.{d}f}"


def best_by(res: pl.DataFrame, **filt) -> pl.DataFrame:
    q = res
    for k, v in filt.items():
        q = q.filter(pl.col(k) == v)
    return q


def card_numbers(tool: str, res: pl.DataFrame, comp: pl.DataFrame) -> dict:
    """Strong and weak strata, cost and the three questions, all read from the tables."""
    species = "all" if tool == "hmmscan" else "zebrafish"
    base = dict(truth_set="pfam", calls="raw", species=species)
    mine_all = best_by(res, tool=tool, stratum_axis="all", **base)
    out: dict = {"species": species, "rows": []}
    if mine_all.height == 0:
        return out
    best = mine_all.sort(["fmax", "setting"], descending=[True, False]).row(0, named=True)
    out["best_setting"] = best["setting"]
    out["all_settings"] = res.filter(pl.col("tool") == tool).select("setting").unique().to_dicts()
    out["best_all"] = best
    others = res.filter(pl.col("tool") != tool)

    comparisons = []
    for axis in ("identity", "plddt", "feature_length_bin"):
        mine = best_by(res, tool=tool, setting=best["setting"], stratum_axis=axis, **base)
        for r in mine.filter(pl.col("n_truth_instances") >= MIN_N).iter_rows(named=True):
            o = best_by(others, stratum_axis=axis, stratum=r["stratum"], **base)
            if o.height == 0:
                continue
            ob = o.sort(["fmax", "tool", "setting"], descending=[True, False, False]).row(0, named=True)
            comparisons.append({
                "axis": axis, "stratum": r["stratum"], "fmax": r["fmax"],
                "n": r["n_truth_instances"], "other_tool": ob["tool"],
                "other_setting": ob["setting"], "other_fmax": ob["fmax"],
                "margin": r["fmax"] - ob["fmax"],
            })
    comparisons.sort(key=lambda c: (-c["margin"], c["axis"], c["stratum"]))
    out["strong"] = comparisons[:2]
    out["weak"] = list(reversed(comparisons[-2:])) if len(comparisons) > 2 else []

    # Swiss-Prot feature types, same relative, this tool's best setting there.
    sp = best_by(res, tool=tool, truth_set="swissprot", calls="raw", species=species,
                 stratum_axis="feature_type")
    if sp.height:
        s_all = best_by(res, tool=tool, truth_set="swissprot", calls="raw", species=species,
                        stratum_axis="all").sort(["fmax", "setting"], descending=[True, False]).row(0, named=True)
        sp = sp.filter((pl.col("setting") == s_all["setting"]) & (pl.col("n_truth_instances") >= MIN_N)) \
            .sort(["fmax", "stratum"], descending=[True, False])
    if sp.height:
        out["sp_setting"] = s_all["setting"]
        out["sp_best"] = sp.row(0, named=True)
        out["sp_worst"] = sp.row(sp.height - 1, named=True)

    c = comp.filter((pl.col("tool") == tool) & (pl.col("setting") == best["setting"]))
    here = c.filter(pl.col("species") == species)
    out["cost_here"] = here.row(0, named=True) if here.height else None
    if c.height:
        out["cost_range"] = (c["cpu_h_per_1000_queries"].min(), c["cpu_h_per_1000_queries"].max(), c.height)
        out["ram_max"] = c["peak_rss_gb"].max()

    ident = {r["stratum"]: r for r in best_by(res, tool=tool, setting=best["setting"],
                                              stratum_axis="identity", **base).iter_rows(named=True)}
    out["identity"] = ident
    length = {r["stratum"]: r for r in best_by(res, tool=tool, setting=best["setting"],
                                               stratum_axis="feature_length_bin", **base).iter_rows(named=True)}
    out["length"] = length
    return out


def stratum_words(axis, stratum):
    v = STRATUM_WORDS[axis].get(stratum, stratum)
    if axis == "identity":
        return "no same-family domain in the relative" if stratum == "no_homolog" else f"identity {v} to the closest same-family domain"
    if axis == "feature_length_bin":
        return f"regions {v} long"
    if axis == "plddt":
        return f"AlphaFold confidence (pLDDT) {v}"
    return v


UNREDUCED = {"protein20"}  # kmerseek alphabets that keep all 20 amino acids


def compares_words(tool: str, res: pl.DataFrame) -> str:
    """What the tool compares. For kmerseek, adds how many settings keep all 20 amino acids."""
    words = TOOLS[tool]["compares"]
    if tool != "kmerseek":
        return words
    settings = res.filter(pl.col("tool") == tool)["setting"].unique().to_list()
    # A setting name that does not fit the pattern is counted as a setting but not as unreduced,
    # as setting_words() also falls back to the raw name.
    found = [re.fullmatch(r"(.+)_k\d+_lc(False|True)", x) for x in settings]
    alpha = [m[1] for m in found if m]
    full = sorted({a for a in alpha if a in UNREDUCED})
    if not full:
        return words
    n = sum(a in UNREDUCED for a in alpha)
    return (f"{words} Of the {len(settings)} settings here, {n} (alphabet {', '.join(full)}) keep all 20 "
            "amino acids.")


def card_markdown(tool: str, nums: dict, src: dict) -> str:
    t = TOOLS[tool]
    sp_name = SPECIES[nums["species"]]
    where = ("Pfam truth set, raw calls, no relative (hmmscan searches the Pfam models)"
             if nums["species"] == "all" else DEFAULT_WORDS)
    L = [f"# {t['name']}", "",
         f"Tool id `{tool}`. Numbers from {src['repo']} commit `{src['commit'][:8]}`.", "",
         "## What it compares", "", nums["compares"], "",
         "## What it needs", ""]
    for k, v in t["needs"].items():
        L.append(f"- {k}: {'yes' if v else 'no'}")
    L += ["", "## Reference searched", "", t["reference"], "",
          "## How to read its score", "", t["score"], ""]

    L += ["## Strong and weak strata", ""]
    if "best_setting" not in nums:
        L += ["Not run under the Pfam truth set for this relative.", ""]
    else:
        b = nums["best_all"]
        L += [f"Under the {where}, its best setting is `{nums['best_setting']}`: Fmax "
              f"{fnum(b['fmax'])} over {b['n_truth_instances']:,} true instances. Below, each "
              "stratum compares this setting with the best setting of any other tool in that "
              "same stratum, so the other tool's setting can change from line to line. "
              f"Only strata with at least {MIN_N} true instances are compared.", ""]
        if nums["strong"]:
            L.append("Where it is closest to, or furthest ahead of, the best other tool:")
            L.append("")
            for c in nums["strong"]:
                L.append(f"- {stratum_words(c['axis'], c['stratum'])}: Fmax {fnum(c['fmax'])} "
                         f"(n = {c['n']:,}); best other: {TOOLS[c['other_tool']]['name']} "
                         f"`{c['other_setting']}`, {fnum(c['other_fmax'])}.")
            L.append("")
        if nums["weak"]:
            L.append("Where it is furthest behind the best other tool:")
            L.append("")
            for c in nums["weak"]:
                L.append(f"- {stratum_words(c['axis'], c['stratum'])}: Fmax {fnum(c['fmax'])} "
                         f"(n = {c['n']:,}); best other: {TOOLS[c['other_tool']]['name']} "
                         f"`{c['other_setting']}`, {fnum(c['other_fmax'])}.")
            L.append("")
        if not nums["strong"] and not nums["weak"]:
            L += ["No other tool was scored in the same strata, so no comparison: not run.", ""]
        if "sp_best" in nums:
            sb, sw = nums["sp_best"], nums["sp_worst"]
            L += [f"Swiss-Prot features, raw calls, {sp_name}, setting `{nums['sp_setting']}`: "
                  f"best feature type {sb['stratum']} ({FEATURES.get(sb['stratum'], '')}), Fmax "
                  f"{fnum(sb['fmax'])} (n = {sb['n_truth_instances']:,}); worst {sw['stratum']} "
                  f"({FEATURES.get(sw['stratum'], '')}), Fmax {fnum(sw['fmax'])} "
                  f"(n = {sw['n_truth_instances']:,}).", ""]
        else:
            L += ["Swiss-Prot feature types: not run.", ""]

    L += ['## Known failure modes {#failure-modes}', ""]
    L += [f"- {f}" for f in t["failure_modes"]]
    L.append("")

    L += ["## Cost per 1,000 queries", ""]
    ch = nums.get("cost_here")
    if ch:
        target = "scanning Pfam's models" if nums["species"] == "all" else f"searching {sp_name}"
        gpu = ch["gpu_h_per_1000_queries"]
        cost = ch["cpu_h_per_1000_queries"] * R_CPU + gpu * R_GPU
        gpu_words = (f" plus {gpu:.3g} GPU-hours for predicting the queries' 3Di letters"
                     if gpu else "")
        price_words = (f"${R_CPU:.6g} per CPU-hour and ${R_GPU} per GPU-hour" if gpu
                       else f"${R_CPU:.6g} per CPU-hour")
        L += [f"Setting `{nums['best_setting']}`, {target}: "
              f"{ch['cpu_h_per_1000_queries']:.3g} CPU-hours{gpu_words}, measured on Sherlock. "
              f"Peak memory {ch['peak_rss_gb']:.1f} GB. That is about ${cost:.3g} at {price_words}."]
        if ch["n_completed_runs"] > 1:
            L += [f"This search completed {ch['n_completed_runs']} times; the runs took "
                  f"{ch['cpu_h_per_1000_queries_min']:.3g} to {ch['cpu_h_per_1000_queries_max']:.3g} "
                  "CPU-hours per 1,000 queries, and the newest is shown."]
        lo, hi, n = nums["cost_range"]
        if n > 1:
            L += [f"Across the {n} relatives searched with this setting: {lo:.3g} to {hi:.3g} "
                  f"CPU-hours per 1,000 queries; peak memory up to {nums['ram_max']:.1f} GB."]
        L += [""]
    elif "best_setting" in nums:
        L += [f"Setting `{nums['best_setting']}`: not measured (no task record holds its search).", ""]
    else:
        L += ["Not run.", ""]
    L += ["CPU-hours count the search only, not building the relative's database.", ""]

    L += ["## Licence", "",
          f"- Licence: {t['licence']} ([source]({t['licence_url']}))",
          f"- Commercial use allowed: {t['commercial']}", ""]

    settings = sorted({r["setting"] for r in nums.get("all_settings", [])})
    if settings:
        L += ["## Settings in the table", ""]
        L += [f"- `{st}`: {setting_words(tool, st)}" for st in settings]
        L += [""]
    L += ["## Version, container, command", "",
          f"- Version: {t['version']}", f"- Container: `{t['container']}`", "",
          "```bash", t["command"], "```", "", t["command_note"], ""]

    L += ["## Will it work for you?", ""]
    L += questions(tool, nums)
    return "\n".join(L) + "\n"


def questions(tool: str, nums: dict) -> list[str]:
    """Three yes/no questions. Each answer is the Fmax range the table shows for it."""
    t = TOOLS[tool]
    q = []

    def answer(rows: dict, yes: list[str], no: list[str], words: dict) -> str | None:
        ok = {k: r for k, r in rows.items() if r["n_truth_instances"] >= MIN_N}
        y = [k for k in yes if k in ok]
        n = [k for k in no if k in ok]
        if not y or not n:
            return None
        show = lambda ks: ", ".join(  # noqa: E731
            f"{words[k]} {fnum(ok[k]['fmax'])} (n = {ok[k]['n_truth_instances']:,})" for k in ks)
        return f"If yes, Fmax here is {show(y)}. If no, {show(n)}."

    base_words = ("Pfam truth set, raw calls, no relative searched" if nums["species"] == "all"
                  else DEFAULT_WORDS)
    where = f"{base_words}, setting `{nums.get('best_setting')}`"
    a1 = answer(nums.get("identity", {}), ["40-60%", "60-100%"], ["0-20%", "20-30%", "30-40%"],
                STRATUM_WORDS["identity"])
    if a1:
        q.append("1. **Is the closest same-family domain in the relative you will search at least "
                 f"40% identical, for most of your proteins?** {a1} ({where}; strata with at least "
                 f"{MIN_N} true instances.)")
    elif nums.get("identity"):
        q.append("1. **Is the closest same-family domain in the relative you will search at least "
                 f"40% identical?** Too few true instances (under {MIN_N}) in the identity strata to say.")
    else:
        q.append("1. **Is every family you expect to find already in Pfam?** If no, this tool "
                 "cannot find it: it only reports families that have a Pfam model.")
    if t["requirement_question"]:
        a, b = t["requirement_question"]
        q.append(f"2. **{a}** {b}")
    else:
        a2 = answer(nums.get("length", {}), ["61-120", "121-250", "251+"],
                    ["2-15", "16-30", "31-60"], STRATUM_WORDS["feature_length_bin"])
        q.append("2. **Are the features you care about longer than 60 residues?** "
                 + (f"{a2} ({where}.)" if a2 else "Fmax by region length for this tool: not run."))
    ch = nums.get("cost_here")
    if ch:
        gpu = ch["gpu_h_per_1000_queries"]
        extra = f" and {gpu:.3g} GPU-hours" if gpu else ""
        if nums["species"] == "all":
            q.append(f"3. **Can you spend about {ch['cpu_h_per_1000_queries']:.3g} CPU-hours per "
                     "1,000 proteins?** That is the measured cost of scanning them against Pfam's "
                     "models.")
        else:
            q.append(f"3. **Can you spend about {ch['cpu_h_per_1000_queries']:.3g} CPU-hours{extra} "
                     "per 1,000 proteins for each relative you search?** That is the measured "
                     f"cost against {SPECIES[nums['species']]}; the range over relatives is under "
                     "\"Cost per 1,000 queries\" above.")
    else:
        q.append("3. **Can you afford the search?** Its cost was not measured in this run.")
    return q


def page_card(tool: str, md: str, src: dict) -> str:
    body_html = markdown.markdown(md, extensions=["fenced_code", "attr_list", "tables"])
    body = f'<div class="card">{body_html}</div>\n<p><a href="index.html">All tool cards</a> · ' \
           f'<a href="{tool}.md">this card as Markdown</a> · <a href="{tool}.json">as JSON</a></p>'
    return layout(f"{TOOLS[tool]['name']} card", "tools", body, src, depth=1,
                  description=f"What {TOOLS[tool]['name']} compares, what it needs, where it is strong and weak, and what it costs.")


def page_tools_index(src: dict, tools_used: set[str]) -> str:
    items = []
    for kind in KINDS:
        for t, info in TOOLS.items():
            if info["kind"] == kind and t in tools_used:
                items.append(f'<li><span class="kind k-{kind}" aria-hidden="true"></span>'
                             f'<a href="{t}.html"><b>{esc(info["name"])}</b></a><br>'
                             f'<span class="muted">{esc(KINDS[kind]["label"])}</span></li>')
    body = f"""<h1>Tool cards</h1>
<p class="lede">One card per tool: what it compares, what it needs, how to read its score, where it
is strong and weak in the table, what it costs, and the exact command that was run.</p>
{legend_kinds(tools_used)}
<ul class="tools">{"".join(items)}</ul>"""
    return layout("Tool cards", "tools", body, src, depth=1,
                  description="One card per protein annotation tool.")


def parse_coverage(md: str):
    lines = [ln for ln in md.splitlines() if ln.startswith("|")]
    header = [c.strip() for c in lines[0].strip("|").split("|")]
    rows = [[c.strip() for c in ln.strip("|").split("|")] for ln in lines[2:]]
    return header[2:], rows


def page_coverage(cov_md: str, src: dict, species_mya: dict) -> str:
    tools, rows = parse_coverage(cov_md)
    kinds = list(KINDS)
    order = sorted(range(len(tools)), key=lambda i: (kinds.index(TOOLS[tools[i]]["kind"]), list(TOOLS).index(tools[i])))
    axis_names = {"truth set": "Truth set", "dedup": "Dedup or raw", "species": "Relative searched",
                  "identity": "Nearest reviewed relative (% identity)",
                  "feature_length_bin": "Region type and length", "plddt": "Disorder (mean pLDDT)",
                  "feature_type": "Feature type (Swiss-Prot key)"}

    def value_words(axis, v):
        if axis == "truth set":
            return TRUTH[v]
        if axis == "species":
            return SPECIES[v] + (f" ({int(species_mya[v])} Mya)" if v in species_mya else "")
        if axis in STRATUM_WORDS:
            return STRATUM_WORDS[axis].get(v, v)
        return v

    head = "".join(f'<th scope="col"><span class="kind k-{TOOLS[tools[i]]["kind"]}" aria-hidden="true"></span>'
                   f'<a href="tools/{tools[i]}.html">{esc(TOOLS[tools[i]]["name"])}</a></th>' for i in order)
    body_rows, current, todo = [], None, {tools[i]: [] for i in order}
    n_on = n_off = 0
    for r in rows:
        axis, value, cells = r[0], r[1], r[2:]
        if axis != current:
            body_rows.append(f'<tr class="axisrow"><td colspan="{len(tools) + 1}">{esc(axis_names[axis])}</td></tr>')
            current = axis
        tds = []
        for i in order:
            on = cells[i] == "■"
            n_on += on
            n_off += not on
            if not on:
                todo[tools[i]].append(f"{axis_names[axis].split(' (')[0].lower()}: {value_words(axis, value)}")
            tds.append(f'<td data-measured="{"1" if on else "0"}"><span class="sq{" on" if on else ""}" '
                       f'role="img" aria-label="{"measured" if on else "not run"}"></span></td>')
        body_rows.append(f'<tr><td class="txt">{esc(value_words(axis, value))}</td>{"".join(tds)}</tr>')
    todo_html = "".join(
        f"<li><b>{esc(TOOLS[t]['name'])}</b><ul>" + "".join(f"<li>{esc(x)}</li>" for x in v) + "</ul></li>"
        for t, v in todo.items() if v)
    body = f"""<h1>Coverage</h1>
<p class="lede">What has been measured, and what has not. Every empty square is a run still to do.</p>
<figure>
<figcaption><b>Figure 2.</b> Tool by stratum. A square is filled when the results table has at
least one row for that tool with that value (under any other filters), and empty when it has
none: not run. {n_on} squares are filled and {n_off} are empty.</figcaption>
<div class="legend" aria-label="Key to Figure 2">
<span class="item"><span class="sq on"></span> measured: at least one row</span>
<span class="item"><span class="sq"></span> not run: no row</span>
</div>
{legend_kinds(set(tools))}
<div class="tablebox"><table class="cov" id="cov"><thead><tr><th class="txt" scope="col">Value</th>{head}</tr></thead>
<tbody>{"".join(body_rows)}</tbody></table></div>
</figure>
<h2>What to run next</h2>
<p class="prose">Each empty square above, by tool:</p>
<ul class="prose">{todo_html}</ul>"""
    return layout("Coverage", "coverage", body, src,
                  description="Which tool and stratum combinations have been measured and which have not been run.")


def page_methods(res: pl.DataFrame, comp: pl.DataFrame, src: dict, prov: dict) -> str:
    ex = best_by(res, tool="hmmer3_phmmer", setting="default", truth_set="pfam", calls="raw",
                 species="zebrafish", stratum_axis="all", stratum="all").row(0, named=True)
    P, R = ex["fmax_precision"], ex["fmax_recall"]
    f_check = 2 * P * R / (P + R)
    assert abs(f_check - ex["fmax"]) < 1e-9, (f_check, ex["fmax"])
    cx = comp.filter((pl.col("tool") == "hmmer3_phmmer") & (pl.col("species") == "zebrafish")).row(0, named=True)
    cpu_h = cx["realtime_s"] * cx["cpu_percent"] / 100 / 3600
    assert abs(cpu_h - cx["cpu_h"]) < 1e-12
    per1k = cpu_h * 1000 / cx["n_queries"]
    cost = per1k * R_CPU
    ded = best_by(res, tool="hmmer3_phmmer", setting="default", truth_set="pfam", calls="dedup",
                  species="zebrafish", stratum_axis="all", stratum="all").row(0, named=True)
    n_rows = res.height
    n_multi = comp.filter(pl.col("n_completed_runs") > 1).height
    pr5 = comp.filter(pl.col("tool") == "prostt5").row(0, named=True)
    gpu_k = pr5["gpu_h_per_1000_queries"]
    gpu_s = pr5["gpu_h"] * 3600
    pfn_all = best_by(res, tool="hmmer3_phmmer", truth_set="pfamn", calls="raw", species="zebrafish",
                      stratum_axis="all").row(0, named=True)["n_truth_instances"]
    pfn_nh = best_by(res, tool="hmmer3_phmmer", truth_set="pfamn", calls="raw", species="zebrafish",
                     stratum_axis="identity", stratum="no_homolog").row(0, named=True)["n_truth_instances"]
    pfn = {"all": pfn_all, "nohom": pfn_nh}
    mins, secs = divmod(cx["realtime_s"], 60)
    body = rf"""<h1>Methods</h1>
<div class="prose">
<p>Everything on this site comes from one benchmark run. It searched {prov['n_queries']:,} human
proteins against the proteomes of 15 relatives from the Quest for Orthologs reference proteomes,
release 2020_04. Of the human proteins, 964 are encoded on chromosome 6; the other 34 are immune
proteins (KIR and LILR receptors, CD1 and MR1, and β2-microglobulin). The run finished on 2026-09-13 on Stanford's Sherlock
cluster. Its tables are <span class="mono">results.parquet</span> ({n_rows:,} rows) and
<span class="mono">compute.parquet</span> ({comp.height} rows), built by
<span class="mono">make leaderboard-tables</span> in {src['repo']} at commit
<a class="mono" href="https://github.com/{src['repo']}/commit/{src['commit']}">{src['commit'][:8]}</a>.
These 998 proteins are not a random sample of the human proteome.</p>

<h2>No tool wins everywhere</h2>
<p>No tool wins everywhere. So this board ranks tools within a stratum, a slice of the proteins
by relative, identity, region length, disorder or feature type, and gives no overall score. Two
earlier community benchmarks found the same. The Quest for Orthologs benchmark ran 15 orthology
methods on 20 benchmarks. Among the balanced methods, "no method consistently obtained a better
balance than the other methods across all data sets". Its authors chose not to compute a combined
score, because the right trade-off depends on the application (Altenhoff et al. 2016). The Massive Text Embedding Benchmark (MTEB), for text embedding models,
reported that "no particular text embedding method dominates across all tasks" (Muennighoff et al.
2023).</p>
<p class="refs">Altenhoff, Adrian M., Brigitte Boeckmann, Salvador Capella-Gutierrez, et al.
"Standardized Benchmarking in the Quest for Orthologs." <i>Nature Methods</i> 13, no. 5 (2016):
425–30. <a href="https://doi.org/10.1038/nmeth.3830">https://doi.org/10.1038/nmeth.3830</a>.<br>
Muennighoff, Niklas, Nouamane Tazi, Loic Magne, and Nils Reimers. "MTEB: Massive Text Embedding
Benchmark." In <i>Proceedings of the 17th Conference of the European Chapter of the Association for
Computational Linguistics</i>, 2014–37. Dubrovnik, Croatia, 2023.
<a href="https://doi.org/10.18653/v1/2023.eacl-main.148">https://doi.org/10.18653/v1/2023.eacl-main.148</a>.</p>

<h2>From a search hit to a call</h2>
<p>Each tool reports aligned regions: a stretch of the human protein matched to a stretch of a
protein in the relative. A region becomes a <b>call</b> when it covers at least half of an annotated
domain or feature on the relative's protein. The call names that annotation and sits on the human
protein where the region is. A call is <b>correct</b> when the human protein carries that
annotation and the call overlaps it with an IoU of at least 0.5. <b>IoU</b> (intersection over
union) is the number of residues the call and the true region share, divided by the number of
residues covered by either:</p>
<p>\[\text{{IoU}} = \frac{{|\text{{call}} \cap \text{{true region}}|}}{{|\text{{call}} \cup \text{{true region}}|}}\]</p>
<p>For example, a call on residues 30–129 and a true domain on residues 10–109 share 80 residues
(30–109). Together they cover 120 (10–129). So IoU = 80 / 120 = 0.67, and the call counts as
correct. A call of the right family that misses the region counts as wrong.</p>
<p>A true annotation is <b>reachable</b> when its family occurs somewhere in the relative's
proteome. A family the relative lacks cannot be copied from it by any tool.</p>

<h2>The scores</h2>
<h3>Fmax</h3>
<p><b>Fmax</b> is the best balance of precision and recall a tool reaches at any score cutoff,
counted protein by protein as in the CAFA function-prediction challenge. At a cutoff \(t\), the
precision of protein \(i\) is its correct calls divided by all its calls scoring at least \(t\). Its
recall is the true annotations found divided by its true annotations. Precision is averaged over
the \(m(t)\) proteins with at least one call at or above \(t\). Recall is averaged over all \(n\)
proteins with an annotation, and counts every true annotation, whether or not the relative could
supply it:</p>
<p>\[\begin{{aligned}}
\text{{Pr}}(t) &= \frac{{1}}{{m(t)}}\sum_{{i}} \frac{{\text{{correct}}_i(t)}}{{\text{{calls}}_i(t)}} \\[8pt]
\text{{Rc}}(t) &= \frac{{1}}{{n}}\sum_{{i}} \frac{{\text{{found}}_i(t)}}{{\text{{true}}_i}} \\[8pt]
F_{{\max}} &= \max_t \frac{{2\,\text{{Pr}}(t)\,\text{{Rc}}(t)}}{{\text{{Pr}}(t)+\text{{Rc}}(t)}}
\end{{aligned}}\]</p>
<p>The cutoffs tried are 101 evenly spaced quantiles of the tool's call scores. Worked example:
phmmer searching zebrafish, Pfam truth set, raw calls, all proteins. At the best cutoff (bit score
{ex['fmax_threshold']:.4g}) precision is {P:.4f} and recall is {R:.4f}. So
F = 2 × {P:.4f} × {R:.4f} / ({P:.4f} + {R:.4f}) = {f_check:.4f}, the Fmax in Table 1.</p>

<h3>AUPRC</h3>
<p><b>AUPRC</b>, the area under the precision-recall curve, sums precision over every cutoff,
weighted by the recall gained at that cutoff:</p>
<p>\[\text{{AUPRC}} = \sum_k (R_k - R_{{k-1}})\,P_k\]</p>
<p>Unlike Fmax, AUPRC pools all proteins. \(P_k\) is correct calls ÷ all judged calls at cutoff
\(k\). \(R_k\) is reachable annotations found ÷ all reachable annotations. A tool that makes many calls per protein pays for each wrong one. A call in a
part of a protein that no annotation covers is left out of \(P_k\), since nobody has looked there;
Fmax counts it. Worked
example, same row: AUPRC = {ex['auprc']:.4f}. The curve itself is in the source run
(<span class="mono">all_domain_curves.parquet</span>), not in these tables, so the sum cannot be
recomputed here.</p>

<h3>Median IoU</h3>
<p><b>Median IoU</b> is the middle IoU of all correct calls, with single-residue annotations left
out (an IoU against one residue says nothing about where the ends are). Worked example, same row:
{ex['median_iou_tp']:.3f}, so half of phmmer's correct calls on zebrafish overlap their true domain
by at least that much. A correct call on a region longer than one residue has an IoU of at least
0.5. So the run stores 0 only when there is no such call. Either there are no correct calls at
all, or the correct calls are on single residues only (the 1 aa length bin and the ACT_SITE,
BINDING and SITE features).
The pages show those as <i>no correct calls</i>, not as 0.</p>

<h3>True instances</h3>
<p><b>True instances</b> (n) is the number of annotations on the human proteins in the stratum,
reachable or not. Same row: {ex['n_truth_instances']:,}.</p>

<h3>CPU-hours per 1,000 queries</h3>
<p><b>CPU-hours</b> are taken from the run's Nextflow task records: the search task's run time
multiplied by its average CPU use. {n_multi} of {comp.height} searches completed more than once,
after a code change or a crash. The trace does not say which run wrote the scored
calls, so the newest run gives the headline number and the leaderboard prints the range over all
runs beside it. Only the search is counted; building the relative's database is not, because a
reused database leaves no task record. Dividing by the {cx['n_queries']} queries and multiplying by 1,000
gives the cost per 1,000 queries. Worked example: phmmer against zebrafish ran {int(mins)} min
{secs:.1f} s at {cx['cpu_percent']:.1f}% CPU. That is {cx['realtime_s']:.1f} s × {cx['cpu_percent'] / 100:.3f}
/ 3,600 = {cpu_h:.4f} CPU-hours, or {cpu_h:.4f} × 1,000 / {cx['n_queries']} = {per1k:.4f} CPU-hours
per 1,000 queries. Peak RAM is the task's largest resident memory.</p>
<p>Numbers marked <span class="prov measured">measured</span> come from these records, on Sherlock
(partition hns). No search used a GPU. ProstT5 also has to turn the query sequences into 3Di
shape letters before it can search. That step ran on one GPU for {gpu_s:.0f} s for the
{cx['n_queries']} queries: {gpu_k:.4f} GPU-hours per 1,000 queries, counted on every ProstT5 row. The same step for each relative's proteome is a one-off per relative and, like every
database build, is not counted. Numbers marked
<span class="prov reported">reported</span> would come from a tool's submitter, on hardware they
name; none have been submitted yet.</p>

<h3>Estimated cost</h3>
<p>\[\text{{cost\_usd\_est}} = \text{{CPU-hours}} \times r_\text{{cpu}} + \text{{GPU-hours}} \times r_\text{{gpu}}\]</p>
<p>per 1,000 queries. The default \(r_\text{{cpu}}\) = ${R_CPU:.6g} per CPU-hour is half of AWS's
on-demand price for a c7i.large (2 vCPU, $0.08925 per hour). The default \(r_\text{{gpu}}\) =
${R_GPU} per GPU-hour is a g5.xlarge (one NVIDIA A10G). Both are for US East (N. Virginia), Linux,
from the <a href="{PRICE_PAGE}">EC2 on-demand price page</a> (<a href="{PRICE_FILE}">price
file</a>, published 2026-10-12, read 2026-10-15). Memory is not priced. Worked example: {per1k:.4f} × {R_CPU:.6g} + 0 ×
{R_GPU} = ${cost:.5f} for phmmer against zebrafish. Change either price on the leaderboard page.</p>

<h2>Truth sets</h2>
<h3>Pfam</h3>
<p>Every Pfam-A domain with coordinates on the human proteins, from the Pfam regions file for
UniProt reference proteomes. The same file supplies the domains on each relative's proteins, which
are what a call copies. Pfam families are defined by profile models, so tools that build profiles
(jackhmmer, HH-suite) are graded against the kind of model they build, and hmmscan against its own
models. Release of the regions file: not recorded in the run; the hmmscan models are Pfam-A 38.2.
hmmscan was scored on raw calls only, so it shows "not run" under dedup.</p>
<h3>Pfam-N</h3>
<p>Pfam-N is an extension of Pfam made by a deep-learning model: it labels regions the Pfam
profile models missed. It is only published for Pfam 35.0. This is the one truth set the profile
models did not produce. Its regions were filtered to the human proteins queried here. Few of them
can be copied from any relative: against zebrafish, {pfn['nohom']:,} of the {pfn['all']:,} Pfam-N
regions have no domain of the same family in the zebrafish proteome. So every tool scores low on
Pfam-N, and the set says little about which tool is better.</p>
<h3>Swiss-Prot features</h3>
<p>Curated features from Swiss-Prot entries, of 12 types (the feature keys on the leaderboard,
such as TRANSMEM for a membrane-spanning segment and ACT_SITE for an active site residue). They
come from the literature, not from any sequence or structure model. Single-residue features
(ACT_SITE, BINDING, SITE) are scored by whether the call covers the residue, since an IoU against
one residue cannot reach 0.5. A Swiss-Prot feature counts as reachable when the relative has a
protein that carries the same feature type and shares a Pfam family with the human protein.</p>

<h2>Dedup against raw</h2>
<p><b>Raw</b> keeps every call a tool makes. One human region that matches 300 mouse kinases
becomes 300 kinase calls on nearly the same residues, and all but one count as wrong.
<b>Dedup</b> merges calls of the same family on the same human protein that overlap each other with
an IoU of 0.5 or more, keeping the highest-scoring one. Two copies of a domain side by side
barely overlap, so both are kept. Comparing the two separates finding a domain from reporting it many times.
For phmmer on zebrafish (Pfam, all proteins): Fmax {ex['fmax']:.3f} raw and {ded['fmax']:.3f} dedup.</p>

<h2>Strata</h2>
<ul>
<li><b>Nearest reviewed relative, % identity</b>: for each human domain, the percent identity to the
closest domain of the same family in the relative. Bins: 0–20, 20–30, 30–40, 40–60 and 60–100%. A
domain whose family is absent from the relative is "no same-family domain".</li>
<li><b>Nearest reviewed relative, Mya</b>: the relative searched, labelled with how many million
years ago its line split from ours.</li>
<li><b>Region type and length</b>: the length of the annotated region, in residues. Bins up to 60
aa are short features; 61 aa and up is the size of a folded domain. Whole-protein annotations
were not scored in this run.</li>
<li><b>Disorder</b>: the mean AlphaFold confidence (pLDDT, 0–100) of the human protein. Low pLDDT
marks regions without a fixed shape.</li>
<li><b>Feature type</b>: the Swiss-Prot feature key, for the Swiss-Prot truth set only.</li>
</ul>
<p>The run computed each stratum on its own, so two strata cannot be combined; a combination with
no row shows "—" and "not run".</p>

<h2>Checks on this site</h2>
<p>A headless browser renders every filter combination and confirms that each "—" on the
leaderboard is a missing row in results.parquet or compute.parquet. The source table checksums are
in <span class="mono">data/SOURCE.json</span> of the site repository.</p>
</div>
<link rel="stylesheet" href="https://cdnjs.cloudflare.com/ajax/libs/KaTeX/0.16.9/katex.min.css">
<script defer src="https://cdnjs.cloudflare.com/ajax/libs/KaTeX/0.16.9/katex.min.js"></script>
<script defer src="https://cdnjs.cloudflare.com/ajax/libs/KaTeX/0.16.9/contrib/auto-render.min.js"
 onload="renderMathInElement(document.body,{{delimiters:[{{left:'\\[',right:'\\]',display:true}},{{left:'\\(',right:'\\)',display:false}}]}})"></script>
"""
    return layout("Methods", "methods", body, src,
                  description="How each score is defined and computed, how the truth sets were built, and what dedup means.")


from html.parser import HTMLParser


class _Text(HTMLParser):
    """Headings, paragraphs, captions, list items and table cells of <main>, in order."""
    KEEP = {"h1", "h2", "h3", "p", "figcaption", "li", "dt", "dd", "summary", "pre", "td", "th"}

    def __init__(self):
        super().__init__()
        self.out, self.stack, self.in_main, self.skip = [], [], False, 0

    def handle_starttag(self, tag, attrs):
        if tag == "main":
            self.in_main = True
        if tag in ("script", "style", "svg"):
            self.skip += 1
        if self.in_main and tag in self.KEEP:
            self.stack.append([tag, ""])

    def handle_endtag(self, tag):
        if tag in ("script", "style", "svg"):
            self.skip -= 1
        if tag == "main":
            self.in_main = False
        if self.stack and self.stack[-1][0] == tag:
            t, text = self.stack.pop()
            text = " ".join(text.split())
            if text:
                self.out.append({"tag": t, "text": text})

    def handle_data(self, data):
        if self.stack and not self.skip:
            self.stack[-1][1] += data


def page_json(out: Path, rel: str, src: dict, data, compact: bool = False) -> None:
    """Write <page>.json beside <page>: the page's text in reading order plus its data, so an
    agent gets what a person gets."""
    html_text = (out / rel).read_text(encoding="utf-8")
    parser = _Text()
    parser.feed(html_text)
    m = re.search(r"<title>(.*?)</title>", html_text)
    if not m:
        raise SystemExit(f"{rel}: no <title> found; page_json needs one")
    doc = {"page": rel, "title": html.unescape(m.group(1)), "source": src, "text": parser.out, "data": data}
    dump = ({"separators": (",", ":")} if compact else {"indent": 1})
    (out / (rel + ".json")).write_text(
        json.dumps(doc, ensure_ascii=False, allow_nan=False, **dump) + "\n", encoding="utf-8")
    name = rel.split("/")[-1]
    link = f'<p>This page as JSON, for scripts and agents: <a class="mono" href="{name}.json">{name}.json</a></p>\n'
    marker = "</div></footer>"
    if marker not in html_text:
        raise SystemExit(f"{rel}: footer marker {marker!r} not found; the JSON link was not added")
    (out / rel).write_text(html_text.replace(marker, link + marker, 1), encoding="utf-8")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", type=Path, default=Path("data"))
    ap.add_argument("--out", type=Path, default=Path("docs"))
    a = ap.parse_args()
    res, comp, src, prov, cov = load(a.data)

    unknown = set(res["tool"].unique()) - set(TOOLS)
    if unknown:
        raise SystemExit(f"tools with no card facts: {unknown}")
    species_mya = {r["species"]: r["species_mya"] for r in
                   res.select("species", "species_mya").unique().iter_rows(named=True)
                   if r["species_mya"] is not None and not math.isnan(r["species_mya"])}
    tools_used = set(res["tool"].unique())
    rows = row_order(res)
    searched = sorted({f'{r["tool"]}|{r["setting"]}|{r["species"]}'
                       for r in res.select("tool", "setting", "species").unique().iter_rows(named=True)})
    meta = {
        "defaults": DEFAULTS,
        "chiprows": mark_empty(chiprows(species_mya), res),
        "rows": rows,
        "tools": {t: {"name": TOOLS[t]["name"], "kind": TOOLS[t]["kind"], "shape": TOOLS[t]["shape"],
                      "tags": [w for k, w in (("AlphaFold model", "needs AlphaFold model"), ("GPU", "needs GPU"))
                               if TOOLS[t]["needs"][k]]}
                  for t in sorted(tools_used)},
        "kinds": KINDS,
        "species": {s: {"name": SPECIES[s], "mya": int(species_mya[s]) if s in species_mya else None}
                    for s in SPECIES},
        "truthNames": TRUTH,
        "metrics": METRICS,
        "searched": searched,
        "source": src,
    }
    full = {"meta": meta, "results": results_json(res), "compute": compute_json(comp)}
    payload = json.dumps(full, separators=(",", ":"), allow_nan=False)
    payload = payload.replace("</", "<\\/")
    n_q = prov["n_queries"]

    out = a.out
    (out / "tools").mkdir(parents=True, exist_ok=True)
    (out / "data").mkdir(parents=True, exist_ok=True)
    (out / ".nojekyll").write_text("")
    phm = res.filter((pl.col("tool") == "hmmer3_phmmer") & (pl.col("truth_set") == "pfam")
                     & (pl.col("species") == "zebrafish") & (pl.col("stratum_axis") == "all"))
    dd = {f"{k}_{m}": phm.filter(pl.col("calls") == k)[m][0] for k in ("raw", "dedup") for m in ("fmax", "auprc")}
    n_settings = dict(res.select("tool", "setting").unique().group_by("tool").len().iter_rows())
    real = res.filter(pl.col("species") != "all")
    n_relatives = {t: real.filter(pl.col("tool") == t)["species"].n_unique() for t in tools_used}
    truth_sets = {t: set(res.filter(pl.col("tool") == t)["truth_set"].unique()) for t in tools_used}
    gpu_tools = set(comp.filter(pl.col("gpu_h") > 0)["tool"].unique())
    tested = diagram_tested(n_q, tools_used, n_settings, species_mya, n_relatives, truth_sets, gpu_tools)
    (out / "index.html").write_text(page_leaderboard(payload, src, n_q, tools_used, dd, tested))
    (out / "cost.html").write_text(page_cost(payload, src, n_q, tools_used))
    (out / "coverage.html").write_text(page_coverage(cov, src, species_mya))
    (out / "methods.html").write_text(page_methods(res, comp, src, prov))
    (out / "tools" / "index.html").write_text(page_tools_index(src, tools_used))
    for t in sorted(tools_used):
        nums = card_numbers(t, res, comp)
        nums["compares"] = compares_words(t, res)
        md = card_markdown(t, nums, src)
        (out / "tools" / f"{t}.md").write_text(md)
        card = {
            "tool": t, "name": TOOLS[t]["name"], "kind": KINDS[TOOLS[t]["kind"]]["label"],
            "compares": nums["compares"], "needs": TOOLS[t]["needs"],
            "reference": TOOLS[t]["reference"], "score": TOOLS[t]["score"],
            "failure_modes": TOOLS[t]["failure_modes"], "version": TOOLS[t]["version"],
            "licence": TOOLS[t]["licence"], "commercial_use": TOOLS[t]["commercial"],
            "licence_url": TOOLS[t]["licence_url"],
            "container": TOOLS[t]["container"], "command": TOOLS[t]["command"],
            "numbers_from": {"repo": src["repo"], "commit": src["commit"],
                             "filters": "pfam, raw, " + nums["species"]},
            "best_setting": nums.get("best_setting"),
            "strong": nums.get("strong", []), "weak": nums.get("weak", []),
            "cost_per_1000_queries": None if not nums.get("cost_here") else {
                "cpu_h_measured": nums["cost_here"]["cpu_h_per_1000_queries"],
                "peak_rss_gb": nums["cost_here"]["peak_rss_gb"],
                "hardware": nums["cost_here"]["hardware"]},
            "questions": [re.sub(r"\*\*", "", q[3:]) for q in questions(t, nums)],
            "markdown": f"{t}.md",
        }
        (out / "tools" / f"{t}.json").write_text(json.dumps(card, indent=1, allow_nan=False) + "\n")
        (out / "tools" / f"{t}.html").write_text(page_card(t, md, src))
    (out / "data" / "SOURCE.json").write_text(json.dumps(src, indent=1) + "\n")

    # Every page also as JSON at its path plus .json.
    page_json(out, "index.html", src, {"note": "The table is drawn from these rows: results keyed "
              "truth|calls|species|stratum_axis|stratum, then tool|setting -> [fmax, auprc, median_iou_tp, "
              "n_truth_instances, n_tp_calls]; compute keyed tool|setting|species.", **full,
              "prices": {"r_cpu": R_CPU, "r_gpu": R_GPU, "source": PRICE_PAGE, "price_file": PRICE_FILE}}, compact=True)
    page_json(out, "cost.html", src, {"note": "Same rows as index.html.json; the plot is score against "
              "cpu_h_per_1000 for every tool and setting that has both.", "results": full["results"],
              "compute": full["compute"], "rows": full["meta"]["rows"]}, compact=True)
    cov_tools, cov_rows = parse_coverage(cov)
    page_json(out, "coverage.html", src, {"tools": cov_tools, "rows": [
        {"axis": r[0], "value": r[1], "measured": {t: c == "■" for t, c in zip(cov_tools, r[2:])}} for r in cov_rows]})
    page_json(out, "methods.html", src, None)
    page_json(out, "tools/index.html", src, {"cards": [f"{t}.json" for t in sorted(tools_used)]})
    for t in sorted(tools_used):
        page_json(out, f"tools/{t}.html", src, json.loads((out / "tools" / f"{t}.json").read_text()))
    print(f"built {out}: {len(rows)} tool-setting rows, {len(tools_used)} cards, payload {len(payload) / 1e6:.2f} MB")


if __name__ == "__main__":
    main()
