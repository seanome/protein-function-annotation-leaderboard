#!/usr/bin/env python3
"""Build the static site in docs/ from the tables in data/.

Scores and costs come from the frozen tables in data/, including gene-group supplements. A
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
ROOT_DIR = Path(__file__).resolve().parents[1]
from tools import BASELINES, KINDS, SPECIES, TOOLS  # noqa: E402
import best_hit  # noqa: E402
# Search tools and no-search baselines, for anything that only needs a name, kind or shape.
ALL_TOOLS = {**TOOLS, **BASELINES}
import figures  # noqa: E402
import pileup_figures  # noqa: E402
import scope40_page  # noqa: E402
import scope40_rules  # noqa: E402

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
    "stratum": "all", "x": "cost", "y": "fmax", "sort": "fmax", "dir": "desc",
    "view": "best", "r_cpu": R_CPU, "r_gpu": R_GPU,
    # The cost calculator on cost.html: proteins to annotate, and a budget in USD. The budget
    # default was set before any tool's fit was looked at (see the PR); it is only a start.
    "n": 50000, "budget": 10,
}
# One sentence, printed on the page and in its JSON twin.
SCALING = ("Core-hours, cost and wall-clock time scale in a straight line with the number of "
           "proteins, N / 1,000 times the measured value per 1,000 queries; nothing else is scaled.")
# Divergence times from human, in million years (Mya), read by main() from results.parquet's
# target_mya_to_human (TimeTree 5 pairwise ages). E. coli, for which TimeTree has no age, is
# absent. main() fills in DEFAULT_WORDS from it too.
SPECIES_MYA: dict = {}
DEFAULT_WORDS = "Pfam truth set, raw calls, zebrafish as the relative searched"


def mya_label(v: float) -> int:
    """A divergence time as the site shows it: the nearest whole million years."""
    return int(round(v))


def rel_age(sp: str) -> str:
    """A relative's divergence time from human in words: "435 Mya", or that TimeTree has none."""
    return f"{mya_label(SPECIES_MYA[sp]):,} Mya" if sp in SPECIES_MYA else "no TimeTree age"


def rel_order_words(rel_order: list[str]) -> str:
    """Nearest and farthest relative by divergence time, and any with no age, which sort last."""
    aged = [sp for sp in rel_order if sp in SPECIES_MYA]
    no_age = [SPECIES[sp] for sp in rel_order if sp not in SPECIES_MYA]
    w = (f"from the nearest ({SPECIES[aged[0]]}, {rel_age(aged[0])}) to the farthest "
         f"({SPECIES[aged[-1]]}, {rel_age(aged[-1])})")
    return w + (f", then {' and '.join(no_age)}, which has no TimeTree age" if no_age else "")


# A subset of the proteins (a stratum in the tables) enters a card's comparisons and
# questions only with at least this many true instances; below it one or two calls swing
# Fmax from 0 to 1.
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
# The same features as short words, for chips and figure labels; the Swiss-Prot key is
# kept for the hover text and the JSON.
FEATURE_WORDS = {
    "ACT_SITE": "active site", "BINDING": "binding site", "COILED": "coiled coil",
    "DNA_BIND": "DNA-binding region", "DOMAIN": "domain", "INTRAMEM": "in-membrane region",
    "MOTIF": "short motif", "REGION": "region of interest", "REPEAT": "repeat",
    "SITE": "other site", "TRANSMEM": "membrane-spanning", "ZN_FING": "zinc finger",
}
# Subsets an annotator can compute from their own proteins, with no known annotation
# (seanome/2024-kmerseek-analysis results/leaderboard/query_strata/RULES.md): axis, chip-row
# label, help, and (stored bin, chip words). Methods has the commands that compute them.
QUERY_STRATA = [
    ("nearest_identity", "Nearest protein in the relative: % identity",
     "identity of the whole human protein to its best hit in the relative's proteome "
     "(MMseqs2, E-value under 0.001). For your proteins: search the proteome you copy "
     "annotations from",
     [("no hit", "no hit"), ("<30%", "under 30%"), ("30-50%", "30–50%"), ("50-90%", "50–90%"),
      (">=90%", "90% or more")]),
    ("membrane", "Membrane class",
     "DeepTMHMM's call for the protein: crosses the membrane as helices, as a beta-barrel, "
     "or neither",
     [("alpha-helical TM", "helices cross the membrane"), ("beta-barrel", "beta-barrel"),
      ("neither", "neither")]),
    ("low_complexity", "Low-complexity share",
     "share of the protein's residues that SEG masks as low complexity (repeats of a few "
     "amino acids)",
     [("<5%", "under 5%"), ("5-20%", "5–20%"), (">20%", "over 20%")]),
    ("protein_length", "Protein length", "residues in the whole protein",
     [("<100", "under 100 aa"), ("100-300", "100–300 aa"), ("300-1000", "300–1,000 aa"),
      (">1000", "over 1,000 aa")]),
    ("region_length", "Region length (end − start + 1)",
     "residues in the annotated region the call must find",
     [("<30", "under 30 aa"), ("30-100", "30–100 aa"), (">100", "over 100 aa")]),
    ("family_superkingdoms", "Pfam family: found in archaea, bacteria, eukaryotes",
     "how many of the three domains of life have a protein with the region's Pfam family, "
     "in Pfam 38's reference proteomes; Pfam truth sets only",
     [("1", "one"), ("2", "two"), ("3", "all three"), ("not found", "not found")]),
    ("family_phyla", "Pfam family: phyla",
     "how many phyla have a protein with the region's Pfam family, in Pfam 38's reference "
     "proteomes; Pfam truth sets only",
     [("1", "1"), ("2-5", "2–5"), ("6-20", "6–20"), (">20", "over 20"), ("not found", "not found")]),
    ("busco", "BUSCO gene model",
     "BUSCO (primates_odb12) on the whole human proteome: the protein is a complete or a "
     "fragmented copy of a gene expected in every primate, or not one of those genes",
     [("complete", "complete"), ("fragmented", "fragmented"), ("not a BUSCO gene", "not a BUSCO gene")]),
]
SPECIES_GROUPS = [
    # Within a group, nearest first by TimeTree 5 age (mouse and rat tie at 84 Mya, cow and dog at 89).
    ("mammals", ["ptroglodytes", "mouse", "rnorvegicus", "btaurus", "clupus", "mdomestica"]),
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


# kmerseek alphabets in size groups, smallest first: 2 letters, 4-5 letters, then the 20
# amino acids unreduced. Every list, legend and panel of kmerseek settings uses this order.
ALPHA_ORDER = ["hp_thomas_dill2", "gbmr4", "wwmj5", "protein20"]
# Short plain names for settings, shown in tables and panels; the code name is the hover text.
SETTING_LABEL = {
    ("hmmer3_phmmer", "default"): "default options",
    ("hmmer3_jackhmmer", "n3"): "3 rounds",
    ("mmseqs2_seqseq", "s7"): "sensitivity 7",
    ("mmseqs2_iterative", "s7"): "sensitivity 7, 3 rounds",
    ("hhblits", "single_seq"): "single-protein profiles",
    ("foldseek", "3di_aa"): "shape letters + amino acids",
    ("prostt5", "3di_from_seq"): "shape letters from sequence",
    ("hmmscan", "direct"): "Pfam models",
}
KMER_SETTING = re.compile(r"(.+)_k(\d+)_lc(False|True)")
# No-search baseline settings: what each one is called against.
BASELINE_SETTING = {
    "w19_t1.6_transmem": "window 19, above 1.6, called TRANSMEM",
    "w19_t1.6_intramem": "window 19, above 1.6, called INTRAMEM",
    "long_t0.5_min20_region": "above 0.5 for 20+ residues, called REGION",
    "v3_t0.5_min20_region": "above 0.5 for 20+ residues, called REGION",
    "segmasker_default_repeat": "default settings, called REPEAT",
    "length_bin": "most common family of the length bin",
}


def setting_label(tool: str, setting: str) -> str:
    """"gbmr4, k = 21" for kmerseek (plus a note when low-complexity k-mers were removed)."""
    m = KMER_SETTING.fullmatch(setting)
    if tool in {"kmerseek", "kmerseek_06_pilot"} and m:
        return f"{m[1]}, k = {m[2]}" + (", low-complexity removed" if m[3] == "True" else "")
    return SETTING_LABEL.get((tool, setting), setting)


def setting_key(tool: str, setting: str) -> tuple:
    """Sort key: kmerseek by alphabet size group, then k; other tools by setting name."""
    m = KMER_SETTING.fullmatch(setting)
    if tool in {"kmerseek", "kmerseek_06_pilot"} and m:
        a = ALPHA_ORDER.index(m[1]) if m[1] in ALPHA_ORDER else len(ALPHA_ORDER)
        return (a, int(m[2]), m[3], setting)
    return (0, 0, "", setting)


def setting_words(tool: str, setting: str) -> str:
    if (tool, setting) in SETTING_WORDS:
        return SETTING_WORDS[(tool, setting)]
    m = re.fullmatch(r"(.+)_k(\d+)_lc(False|True)", setting)
    if tool in {"kmerseek", "kmerseek_06_pilot"} and m:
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
# The columns Figure 3 on cost.html can put on its axes. Scores run 0 to 1 on a linear
# axis, higher is better. Cost, time and memory span orders of magnitude and go on an
# axis where each step is ten times the last, lower is better. "less" finishes the
# sentence "no other tool is both ... and better" for the line through the best trade-offs;
# "short" names the quantity in the list of rows not plotted.
AXES = [
    {"id": "fmax", "label": "Fmax, 0 to 1", "short": "Fmax", "kind": "score", "better": "higher"},
    {"id": "auprc", "label": "AUPRC, 0 to 1", "short": "AUPRC", "kind": "score", "better": "higher"},
    {"id": "iou", "label": "Median IoU of correct calls, 0 to 1", "short": "median IoU", "kind": "score",
     "better": "higher"},
    # "{n}" is the calculator's number of proteins; these three scale with it.
    {"id": "cost", "label": "Estimated cost, USD, to search {n} proteins against one relative", "short": "cost",
     "kind": "cost", "better": "lower", "less": "cheaper", "scales": True},
    {"id": "cpu", "label": "Core-hours to search {n} proteins against one relative", "short": "core-hours",
     "kind": "cost", "better": "lower", "less": "cheaper in core-hours", "scales": True},
    {"id": "wall", "label": "Wall-clock hours to search {n} proteins against one relative, at the cores the run used",
     "short": "wall-clock time", "kind": "cost", "better": "lower", "less": "faster", "scales": True},
    {"id": "ram", "label": "Peak RAM of the search, GB", "short": "peak RAM", "kind": "cost", "better": "lower",
     "less": "lighter on memory"},
    {"id": "db", "label": "Database build, core-hours per database built", "short": "database build time",
     "kind": "cost", "better": "lower", "less": "quicker to build its databases"},
]
# Definitions shown beside a column name or label (docs/assets/terms.js). The wording follows
# the Methods page and Table 1's text, so the site says one thing. Each links to its section of
# explainers.html. Values are HTML.
TERMS = {
    "fmax": ("Fmax", "explainers.html#fmax",
             "The best balance of precision and recall at any one score cutoff, with both worked "
             "out protein by protein and averaged. Precision is the share of calls that are correct; recall is "
             "the share of true annotations found. 0 to 1, higher is better."),
    "auprc": ("AUPRC", "explainers.html#auprc",
              "Area under the precision-recall curve: precision summed over every score cutoff, "
              "weighted by the recall gained there. It pools every call of every protein into one "
              "list. 0 to 1, higher is better."),
    "iou": ("Median IoU", "explainers.html#iou",
            "How well a correct call's ends match the true region. IoU is the residues the call and "
            "the region share divided by the residues either covers: 1 is a perfect match. The "
            "median is the middle IoU over all correct calls."),
    "n": ("True instances", "explainers.html#fmax",
          "The number of known annotations on the human proteins in this slice, whether or not the "
          "relative could supply them. Recall in Fmax is counted out of these."),
    "cpu": ("Core-hours per 1,000 queries", "explainers.html#cost",
            "Cores the search reserved × its wall time, for the search alone, divided by the number "
            "of relatives searched and scaled to 1,000 human proteins. A task that sat partly idle "
            "still counts all its cores. Less is cheaper."),
    "cpu_rep": ("CPU-h reported", "explainers.html#cost",
                "CPU-hours per 1,000 queries as reported by a tool's submitter, on hardware they "
                "name. None have been submitted yet."),
    "ram": ("Peak RAM", "explainers.html#cost",
            "The largest resident memory, in GB, of any of the search's tasks, from the run's task "
            "records. Memory is not priced in the cost."),
    "gpu": ("GPU-hours", "explainers.html#cost",
            "GPU time the search used, per 1,000 queries. No search here used a GPU. ProstT5 used "
            "one to predict 3Di shape letters while building its databases; that time is on its "
            "card."),
    "cost": ("Estimated cost", "explainers.html#cost",
             "Estimated cost in US dollars per 50k proteins: 50 × (core-hours × r_cpu + GPU-hours × "
             "r_gpu), using hours per 1,000 queries. Prices r_cpu and r_gpu are per hour. The default prices are AWS on-demand "
             "rates."),
    "calls": ("Raw or dedup", "explainers.html#dedup",
              "Raw keeps every call a tool makes. Dedup merges calls of the same family on the same "
              "protein that overlap with an IoU of 0.5 or more, keeping the highest-scoring one, so "
              "one domain hit by many of the relative's proteins counts once."),
    "wall": ("Wall-clock hours per 1,000 queries", "explainers.html#cost",
             "How long the search took from start to finish on the cores it was given (4 to 16), "
             "per relative searched, scaled to 1,000 human proteins. Less is faster."),
    "db": ("Database build", "explainers.html#cost",
           "Core-hours to build one relative's search database, done once before any search. "
           "The mean over the builds the run's task records hold. Not in the per-query cost."),
    "weak": ("Weak hits right", "methods.html#weak-hits",
             "Of the dark proteins of one species (no phmmer, jackhmmer or MMseqs2 hit at E ≤ 1) "
             "whose best hit from this tool has E between 1 and 10 and a target with a Pfam "
             "family: the share where the target shares a Pfam family with the query and the hit "
             "covers a domain of that family on the query. Test half of the proteins; n in "
             "brackets; grey under 30. Measured on the dark set, not on the benchmark above, so "
             "it does not change with the filters."),
    "measured": ("measured", "explainers.html#cost",
                 "Measured on Stanford's Sherlock cluster, from the run's own task records."),
    "reported": ("reported", "explainers.html#cost",
                 "Reported by the tool's submitter, on the hardware they name. None yet."),
}


# The same terms in everyday words, for a reader who has never met them: (a few words shown
# under the column name, one or two plain sentences that open each definition). The fuller,
# technical definition from TERMS follows them, then the link to the worked example.
PLAIN = {
    "fmax": ("right calls, few wrong ones",
             "Does the tool find the real domains and features without adding wrong ones? Fmax "
             "balances the two at the tool's best score cutoff. 1 is perfect; 0 means it found none."),
    "auprc": ("right calls stay on top",
              "Line up every call the tool makes, most confident first. AUPRC asks how well the "
              "correct calls stay near the top of that list, whatever cutoff you pick. 1 is "
              "perfect; 0 means none are correct."),
    "iou": ("how well the ends line up",
            "For the calls that are right, how closely the start and end match the real domain. 1 "
            "means exactly the same residues; 0.5 means half of the residues the two cover "
            "together are shared."),
    "n": ("known annotations to find",
          "How many known domains or features the human proteins have here. A tool can find at "
          "most this many."),
    "cpu": ("computer time used",
            "How much computer time the search took for 1,000 human proteins against one relative. "
            "Lower is cheaper."),
    "cpu_rep": ("the authors' own figure",
                "Computer time the tool's authors report on their own hardware. None sent yet."),
    "ram": ("memory needed",
            "The most memory the search needed at one time. A computer with less memory than this "
            "cannot run it."),
    "gpu": ("graphics-card time",
            "Time on a graphics card (GPU). No search here used one."),
    "cost": ("(20k protein-coding genes, 2.5 isoforms/gene)",
             "What the search would cost, in US dollars, to annotate 50k proteins (20k protein-coding genes, 2.5 isoforms/gene) against one "
             "relative at cloud prices. You can change the prices. Lower is cheaper."),
    "calls": ("count each domain once?",
              "Raw counts every call. Dedup counts a domain once, even when several of the "
              "relative's proteins point to it."),
    "wall": ("time to finish",
             "How long you wait for the search to finish, for 1,000 proteins against one relative."),
    "db": ("set-up time",
           "Time to get the relative's proteins ready to search. It is done once, before any search."),
    "weak": ("is a weak best hit right?",
             "When the tool's best hit on a protein no other search can place is weak (E 1 to "
             "10), how often does it point to a protein of the right family?"),
    "measured": ("timed by us",
                 "We timed it ourselves, on Stanford's Sherlock computer cluster."),
    "reported": ("timed by the authors",
                 "The tool's authors timed it on their own computers."),
}

def term_btn(term: str, where: str, up: str = "") -> str:
    """A "?" button and its definition, for terms.js. `where` makes the id unique on the page."""
    name, href, words = TERMS[term]
    simple = PLAIN[term][1]
    tid = f"tip-{term}-{where}"
    return (f'<button type="button" class="term" data-term="{term}" aria-label="What is {esc(name)}?" '
            f'aria-expanded="false" aria-controls="{tid}" aria-describedby="{tid}">?</button>'
            f'<span class="term-tip" role="tooltip" id="{tid}" hidden><b>{esc(name)}.</b> {simple}'
            f'<span class="term-detail"><b>In detail:</b> {words}</span> '
            f'<a href="{up}{href}">how it works →</a></span>')


STRATUM_WORDS = {
    "identity": dict(IDENTITY),
    "feature_length_bin": dict(LENGTH_SHORT + LENGTH_DOMAIN + [("whole_protein", "whole protein")]),
    "plddt": dict(PLDDT),
    "feature_type": dict(FEATURE_WORDS),
    **{axis: dict(bins) for axis, _, _, bins in QUERY_STRATA},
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
                 "ago its line split from ours, from TimeTree 5",
         "groups": [{"label": g, "chips": [
             c(s, f"{SPECIES[s]} {mya_label(species_mya[s])}") if s in species_mya
             else c(s, SPECIES[s], None if s == "all" else
                    "TimeTree 5 gives no divergence time for human and a bacterium")
             for s in members]} for g, members in SPECIES_GROUPS]},
        {"id": "gene_group", "kind": "stratum", "axis": "gene_group", "label": "Gene group",
         "help": "reviewed UniProt keywords; a protein may belong to several groups. "
                 "Selecting a group clears the other protein subsets",
         "groups": [{"chips": [c("all", "all proteins"), c("immune", "Immune genes"), c("toxin", "Toxins")]}]},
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
         "help": "the kind of Swiss-Prot feature; only the Swiss-Prot truth set has these",
         "groups": [{"chips": [c("all", "any")] + [c(k, FEATURE_WORDS[k], f"{k}: {v}") for k, v in FEATURES.items()]}]},
        *[{"id": axis, "kind": "stratum", "axis": axis, "label": label, "help": help_, "query_side": True,
           "groups": [{"chips": [c("all", "any")] + [c(v, w) for v, w in bins]}]}
          for axis, label, help_, bins in QUERY_STRATA],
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


# The site's pages in reading order. The last two sit under "More" in the header.
NAV = [("index.html", "Leaderboard", "leaderboard"), ("organism.html", "My organism", "organism"), ("tools/index.html", "Tool cards", "tools"),
       ("cost.html", "Compare two columns", "cost"), ("explainers.html", "How the scores work", "explainers"),
       ("pileup.html", "Region pile-up", "pileup"), ("methods.html", "Methods", "methods"), ("why.html", "Why this project", "why")]
NAV_MORE = [("failure-modes.html", "Known failure modes", "failure-modes"), ("alphabets.html", "Reduced alphabets", "alphabets"), ("scope40.html", "SCOPe40 ranking", "scope40"), ("known-cases.html", "Known cases", "known-cases"),
            ("proteins.html", "Protein map", "proteins"),
            ("claims.html", "Claims", "claims"), ("coverage.html", "Coverage", "coverage"),
            ("contribute/index.html", "Contribute", "contribute")]


def layout(title: str, page: str, body: str, src: dict, depth: int = 0,
           head: str = "", description: str = "") -> str:
    up = "../" * depth

    def link(h, t, p):
        keep = " data-keep-filters" if p in ("leaderboard", "cost") else ""
        cur = ' aria-current="page"' if p == page else ""
        return f'<a href="{up}{h}"{keep}{cur}>{t}</a>'

    main_links = "".join(link(*x) for x in NAV)
    more_links = "".join(link(*x) for x in NAV_MORE)
    more_cur = ' class="cur"' if page in {p for _, _, p in NAV_MORE} else ""
    here = next((t for _, t, p in NAV + NAV_MORE if p == page), "Pages")
    commit = src["commit"]
    src_line = (
        f'Numbers from <a href="https://github.com/{src["repo"]}/tree/{commit}/{src["path"]}">'
        f'{src["repo"]}</a> at commit <a class="mono" href="https://github.com/{src["repo"]}/commit/{commit}">'
        f'{commit[:8]}</a> (<span class="mono">{src["path"]}</span>), copied {src["copied_at"][:10]}.'
    )
    if src.get("supplements"):
        src_line += (' Added December 15 pilot: <a href="https://github.com/seanome/2024-kmerseek-analysis/pull/239">'
                     'kmerseek 0.6.0-rc1</a>, Pfam only, mouse and zebrafish. Older rows retain their original run and evaluator.')
    # A short "data from" line right after the page's lede; the full source is in the footer.
    asof = (f'<p class="asof">Data from {fmt_date(src.get("commit_date") or src["copied_at"])}, '
            f'commit <span class="mono">{commit[:8]}</span> (<a href="#source-commit">source</a>)</p>')
    if src.get("supplements"):
        asof += '<p class="asof">Includes kmerseek 0.6.0-rc1 pilot: Pfam, mouse and zebrafish, December 15, 2026. Core-hours are averaged over those two targets.</p>'
    m = re.search(r'<p class="lede">.*?</p>', body, flags=re.S)
    if m:
        body = body[:m.end()] + "\n" + asof + body[m.end():]
    return f"""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1, viewport-fit=cover">
<title>{esc(title)}</title>
<meta name="description" content="{esc(description)}">
<link rel="preconnect" href="https://fonts.googleapis.com">
<link rel="preconnect" href="https://fonts.gstatic.com" crossorigin>
<link rel="stylesheet" href="https://fonts.googleapis.com/css2?family=Fraunces:opsz,wght@9..144,600&family=Source+Sans+3:wght@400;600;700&display=swap">
<link rel="stylesheet" href="{up}assets/site.css">
<link rel="icon" href="{up}assets/favicon.svg" type="image/svg+xml">
<script defer src="{up}assets/terms.js"></script>
<script defer src="{up}assets/nav.js"></script>
{head}
</head>
<body data-page="{page}">
<header class="site"><div class="wrap">
<a class="brand" href="{up}index.html">{SITE}</a>
<nav class="site" aria-label="Pages">{main_links}<details class="navmore"><summary{more_cur}>More</summary>
<div class="navpop">{more_links}</div></details></nav>
<details class="navmenu"><summary aria-label="Pages: {esc(here)}">{esc(here)}</summary>
<div class="navpop">{main_links}{more_links}</div></details>
</div></header>
<main class="wrap" data-page="{page}">
{body}
</main>
<footer class="site"><div class="wrap">
<p id="source-commit" data-commit="{commit}">{src_line}</p>
<p>Site source: <a href="https://github.com/{REPO}">{REPO}</a>. Code font: Fantasque Sans Mono 1.8.0 (SIL Open Font License).</p>
</div></footer>
</body>
</html>
"""


def legend_kinds(tools_used: set[str]) -> str:
    items = []
    for kind, k in KINDS.items():
        names = [ALL_TOOLS[t]["name"] for t in ALL_TOOLS if ALL_TOOLS[t]["kind"] == kind and t in tools_used]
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

EXPERIMENT = "qfo_region_midi_plus"
DATA_DIR = Path("data")
HW: pl.DataFrame | None = None
HW_PROV: dict | None = None
TRUTH_FROM_LONG = {"Pfam-A domain instances": "pfam", "Pfam-N domain instances": "pfamn",
                   "Swiss-Prot features": "swissprot"}
HARDWARE = "Stanford Sherlock, SLURM partition hns"
# Search tool -> the tool name its database-build rows carry in compute.parquet, where the
# two differ. Both MMseqs2 searches use the one database built by the `mmseqs2` step.
BUILD_TOOL = {"mmseqs2_seqseq": "mmseqs2", "mmseqs2_iterative": "mmseqs2"}

NODE_FEATURES_PAGE = "https://www.sherlock.stanford.edu/docs/advanced-topics/node-features/"
TECH_SPECS_PAGE = "https://www.sherlock.stanford.edu/docs/tech/"


def hardware_summary(hw: pl.DataFrame | None, tool: str, setting: str | None, build: bool) -> dict:
    """Partition, nodes, CPU and GPU models of one tool's search tasks (or its database build
    tasks), from data/hardware.parquet (scripts/read_hardware.py). Counts are tasks."""
    if hw is None:
        return {"recorded": False}
    is_build = (pl.col("setting") == "database build") | pl.col("step").str.contains("Index|Db|DB")
    q = hw.filter(pl.col("tool").is_in([tool, tool.split("_")[0]]) & (is_build if build else ~is_build))
    if setting is not None:
        q = q.filter(pl.col("setting").is_in([setting, "database build"]))
    if q.height == 0:
        return {"recorded": False}

    def counts(col):
        return [{"value": v, "n_tasks": n} for v, n in
                q.group_by(col).len().sort(["len", col], descending=[True, False], nulls_last=True).iter_rows()]
    return {
        "recorded": True, "n_tasks": q.height,
        "partitions": counts("partition"),
        "hostname_in_trace": bool(q["trace_hostname"].drop_nulls().len()),
        "n_nodes": q["node"].drop_nulls().n_unique(),
        "n_tasks_without_node": q["node"].null_count(),
        "cpu_models": counts("cpu_model"),
        "gpu_models": [g for g in counts("gpu_model") if g["value"] is not None],
        "n_tasks_with_gpu": int((q["gpus_allocated"] > 0).sum()),
    }


def hardware_words(h: dict, what: str) -> str:
    """One plain sentence (or two) from hardware_summary."""
    if not h.get("recorded"):
        return f"Hardware of {what}: not recorded, since the run's task records hold no such task."
    parts = ", ".join(f"{p['value']}" for p in h["partitions"])
    # A null CPU is a node that `scontrol` answers "Node ... not found" for today.
    cpu = "; ".join(f"{c['value'] or 'not recorded, as scontrol no longer finds the node'} "
                    f"({c['n_tasks']} task{'s' if c['n_tasks'] != 1 else ''})"
                    for c in h["cpu_models"])
    gpu = ("none allocated" if not h["n_tasks_with_gpu"] else
           f"{h['n_tasks_with_gpu']} task{'s' if h['n_tasks_with_gpu'] != 1 else ''} had one: "
           + "; ".join(f"{g['value']} ({g['n_tasks']})" for g in h["gpu_models"]))
    host = ("Host name: from the trace." if h["hostname_in_trace"]
            else "Host name: not recorded in the trace, so the node is the one SLURM's job record (sacct) gives.")
    return (f"Hardware of {what}: Sherlock partition {parts}, from the trace. {host} "
            f"{h['n_tasks']} task{'s' if h['n_tasks'] != 1 else ''} on {h['n_nodes']} "
            f"node{'s' if h['n_nodes'] != 1 else ''}. CPU: {cpu}. GPU: {gpu}.")


def load(data: Path):
    """Read the long tables (one row per experiment, tool, setting, target, truth, stratum and
    metric) and shape the leaderboard's experiment into the columns the pages use."""
    long = pl.read_parquet(data / "results.parquet")
    group_results = data / "gene_groups/results.parquet"
    if group_results.exists():
        long = pl.concat([long, pl.read_parquet(group_results)])
    exp = long.filter(pl.col("experiment") == EXPERIMENT)
    res = (
        exp.filter(pl.col("metric").is_in(["fmax", "fmax_precision", "fmax_recall", "auprc", "median_iou_tp"]))
        .with_columns(
            pl.col("truth_source").replace_strict(TRUTH_FROM_LONG).alias("truth_set"),
            (pl.col("dedup_or_raw") == "dedup").alias("dedup"),
            pl.col("dedup_or_raw").alias("calls"),
            pl.when(pl.col("target_db") == "Pfam-A HMM library").then(pl.lit("all"))
            .otherwise(pl.col("target_db").str.replace("^QfO ", "")).alias("species"),
            pl.col("target_mya_to_human").alias("species_mya"),
            pl.col("stratum_bin").alias("stratum"),
            pl.col("n_instances").alias("n_truth_instances"),
        )
        .pivot(on="metric", index=["truth_set", "dedup", "calls", "tool", "setting", "species", "species_mya",
                                   "stratum_axis", "stratum", "n_truth_instances"], values="value")
        .sort("truth_set", "calls", "species", "stratum_axis", "stratum", "tool", "setting")
    )
    # Compute: one row per tool, setting and step, summed over the relatives searched.
    # cpu_h there is reserved core-hours (cores x wall time). The leaderboard shows the search
    # step per relative: cpu_h / n_target_dbs, per 1,000 queries.
    c = pl.read_parquet(data / "compute.parquet").filter(pl.col("experiment") == EXPERIMENT)
    search = c.filter(pl.col("setting") != "database build").filter(~pl.col("step").str.contains("Index|Db|DB"))
    build = c.filter((pl.col("setting") == "database build") | pl.col("step").str.contains("Index|Db|DB"))
    # Every build row must belong to a tool that searched; otherwise its cost would silently
    # drop off every card (the MMseqs2 build is stored as tool "mmseqs2").
    claimed = {BUILD_TOOL.get(t, t) for t in search["tool"].unique().to_list()}
    orphans = sorted(set(build["tool"].unique().to_list()) - claimed)
    if orphans:
        raise SystemExit(f"compute.parquet has database-build rows for {orphans}, which no search tool "
                         "maps to; add them to BUILD_TOOL in build_site.py")
    rows = []
    for r in search.iter_rows(named=True):
        bt = BUILD_TOOL.get(r["tool"], r["tool"])
        b = build.filter((pl.col("tool") == bt) & pl.col("setting").is_in([r["setting"], "database build"]))
        rows.append({
            "tool": r["tool"], "setting": r["setting"], "step": r["step"],
            "n_relatives": r["n_target_dbs"], "n_queries": r["n_queries"], "cores": r["cores"],
            "wall_s": r["wall_s"], "cpu_h_total": r["cpu_h"],
            "cpu_h_per_1000_queries": r["cpu_h"] / r["n_target_dbs"] * 1000 / r["n_queries"],
            "wall_h_per_1000_queries": r["wall_s"] / 3600 / r["n_target_dbs"] * 1000 / r["n_queries"],
            "peak_rss_gb": r["peak_ram_gb"],
            "gpu": "none" if r["gpu_type"] in (None, "none") else r["gpu_type"],
            "gpu_h_per_1000_queries": 0.0 if r["gpu_h"] is None else r["gpu_h"] / r["n_target_dbs"] * 1000 / r["n_queries"],
            "db_cpu_h": b["cpu_h"].sum() if b.height else None,
            "db_n": int(b["n_target_dbs"].sum()) if b.height else None,
            "db_gpu_h": b["gpu_h"].drop_nulls().sum() if b.height and b["gpu_h"].drop_nulls().len() else None,
            "db_gpu_type": next((g for g in b["gpu_type"].to_list() if g and g != "none"), None) if b.height else None,
            "hardware": HARDWARE, "cpu_h_reported": None, "n_completed_runs": 1,
        })
    comp_ts = pl.DataFrame(rows, infer_schema_length=None)
    # One row per relative this tool and setting searched, all carrying the same mean, so the
    # pages can key cost by relative; a relative it did not search gets no row ("not run").
    # Sorted so that two builds from the same data/ write byte-identical files: unique() and
    # join() do not keep row order.
    searched = res.select("tool", "setting", "species").unique().sort("tool", "setting", "species")
    comp = (searched.join(comp_ts, on=["tool", "setting"], how="inner")
            .sort("tool", "setting", "species", "step"))
    # Figure 1 now uses filled and open markers for "fits the budget" and "over it". A cost
    # reported by a submitter would need its own mark first.
    if comp["cpu_h_reported"].drop_nulls().len():
        raise SystemExit("a reported cost exists: give it a mark on cost.html before building")
    global HW, HW_PROV
    hp = data / "hardware.parquet"
    HW = pl.read_parquet(hp) if hp.exists() else None
    HW_PROV = json.loads((data / "hardware_provenance.json").read_text()) if hp.exists() else None
    src = json.loads((data / "SOURCE.json").read_text())
    prov = json.loads((data / "provenance.json").read_text())
    prov["n_queries"] = int(comp_ts["n_queries"].max())
    cov = (data / "coverage.md").read_text()
    return res, comp, src, prov, cov


NO_SEARCH = "no_search_baselines.parquet"
NO_SEARCH_COMPUTE = "no_search_compute.parquet"


def load_baselines(data: Path, res: pl.DataFrame) -> tuple[pl.DataFrame | None, list[dict]]:
    """The no-search baseline rows, in the shape of `res`, plus their cost rows.

    data/no_search_baselines.parquet (seanome/2024-kmerseek-analysis,
    scripts/build_no_search_baseline_table.py) holds one row per baseline, setting, truth
    set, stratum and metric. `applicable` False marks a cell the baseline cannot address;
    its value is null and the page shows "not applicable". A baseline searches no relative
    and makes no transfers to merge, so its row is the same under every relative and under
    raw and dedup; it is copied to each so that it sits in every view of Table 1. Truth sets
    the site does not offer (the two Swiss-Prot disorder tables) are left out here.
    """
    p = data / NO_SEARCH
    if not p.exists():
        return None, []
    b = pl.read_parquet(p).filter((pl.col("experiment") == EXPERIMENT)
                                  & pl.col("truth_source").is_in(list(TRUTH_FROM_LONG)))
    unknown = set(b["tool"].unique()) - set(BASELINES)
    if unknown:
        raise SystemExit(f"{NO_SEARCH}: baselines with no entry in tools.BASELINES: {unknown}")
    # A setting with no cell it can address on this site (IUPred and metapredict called
    # Disordered or COMPBIAS, SEG called COMPBIAS: their truth sets have no chip here)
    # would be a row of "not applicable" in every view, so it is left out.
    useful = b.filter(pl.col("applicable")).select("tool", "setting").unique()
    b = b.join(useful, on=["tool", "setting"], how="semi")
    if b.filter(~pl.col("applicable") & pl.col("value").is_not_null()).height:
        raise SystemExit(f"{NO_SEARCH}: a not-applicable row carries a value")
    b = (b.filter(pl.col("metric").is_in(["fmax", "fmax_precision", "fmax_recall", "auprc", "median_iou_tp"]))
         .with_columns(pl.col("truth_source").replace_strict(TRUTH_FROM_LONG).alias("truth_set"),
                       pl.col("stratum_bin").alias("stratum"),
                       pl.col("n_instances").alias("n_truth_instances"))
         .pivot(on="metric", index=["truth_set", "tool", "setting", "stratum_axis", "stratum",
                                    "n_truth_instances", "applicable"], values="value"))
    rel = res.select("species", "species_mya").unique()
    calls = pl.DataFrame({"calls": ["raw", "dedup"]})
    base = (b.join(rel, how="cross").join(calls, how="cross")
            .with_columns((pl.col("calls") == "dedup").alias("dedup"))
            .sort("truth_set", "calls", "species", "stratum_axis", "stratum", "tool", "setting"))
    comp_rows = []
    pc = data / NO_SEARCH_COMPUTE
    if pc.exists():
        c = pl.read_parquet(pc)
        for r in c.iter_rows(named=True):
            for st in base.filter(pl.col("tool") == r["tool"])["setting"].unique().sort().to_list():
                for sp in rel["species"].sort().to_list():
                    comp_rows.append({"tool": r["tool"], "setting": st, "species": sp,
                                      "cpu_h_per_1000": r["cpu_h"] * 1000 / r["n_queries"],
                                      "wall_h_per_1000": r["wall_s"] / 3600 * 1000 / r["n_queries"],
                                      "peak_rss_gb": r["peak_ram_gb"]})
    return base, comp_rows


def row_order(res: pl.DataFrame) -> list[dict]:
    kinds = list(KINDS)
    pairs = res.select("tool", "setting").unique().to_dicts()
    pairs.sort(key=lambda r: (kinds.index(TOOLS[r["tool"]]["kind"]), list(TOOLS).index(r["tool"]),
                              setting_key(r["tool"], r["setting"])))
    out = []
    for i, p in enumerate(pairs):
        alpha = KMER_SETTING.fullmatch(p["setting"])
        shape = KMERSEEK_SHAPES.get(alpha[1], "circle") if p["tool"] in {"kmerseek", "kmerseek_06_pilot"} and alpha else TOOLS[p["tool"]]["shape"]
        out.append(dict(p, order=i, label=setting_label(p["tool"], p["setting"]),
                        words=setting_words(p["tool"], p["setting"]), shape=shape))
    return out


def results_json(res: pl.DataFrame, base: pl.DataFrame | None = None) -> dict:
    out: dict[str, dict] = {}
    frames = [res] if base is None else [res, base]
    for f in frames:
        for r in f.iter_rows(named=True):
            key = "|".join([r["truth_set"], r["calls"], r["species"], r["stratum_axis"], r["stratum"]])
            k2 = f'{r["tool"]}|{r["setting"]}'
            if k2 in out.setdefault(key, {}):
                raise SystemExit(f"two rows for {key} {k2}")
            if r.get("applicable", True):
                out[key][k2] = [r["fmax"], r["auprc"], r["median_iou_tp"], r["n_truth_instances"]]
            else:
                # Not applicable: the baseline cannot address this cell. No score, ever.
                out[key][k2] = [None, None, None, r["n_truth_instances"], "na"]
    return out


def compute_json(comp: pl.DataFrame, base_comp: list[dict] | None = None) -> dict:
    out = {}
    for r in base_comp or []:
        # A baseline's own seconds, from its run's task records; no relative is searched
        # and no database is built, so there is no per-relative split and no build cost.
        out[f'{r["tool"]}|{r["setting"]}|{r["species"]}'] = {
            "cpu_h_per_1000": r["cpu_h_per_1000"], "cpu_h_reported_per_1000": None,
            "peak_rss_gb": r["peak_rss_gb"], "gpu": "none", "gpu_h_per_1000": 0.0,
            "hardware": HARDWARE, "n_relatives": 0, "cores": None,
            "wall_h_per_1000": r["wall_h_per_1000"], "db_cpu_h_per_db": None,
            "db_gpu_h_per_db": None, "db_n": None,
        }
    for r in comp.iter_rows(named=True):
        rep = r["cpu_h_reported"]
        out[f'{r["tool"]}|{r["setting"]}|{r["species"]}'] = {
            "cpu_h_per_1000": r["cpu_h_per_1000_queries"],
            "cpu_h_reported_per_1000": None if rep is None else rep * 1000 / r["n_queries"],
            "peak_rss_gb": r["peak_rss_gb"],
            "gpu": r["gpu"],
            "gpu_h_per_1000": r["gpu_h_per_1000_queries"],
            "hardware": r["hardware"],
            "n_relatives": r["n_relatives"],
            "cores": r["cores"],
            "wall_h_per_1000": r["wall_h_per_1000_queries"],
            # Mean core-hours to build one relative's database, over the builds the run's task
            # records hold (a build reused from an earlier run left no record).
            "db_cpu_h_per_db": None if r["db_cpu_h"] is None else r["db_cpu_h"] / r["db_n"],
            "db_gpu_h_per_db": None if r["db_gpu_h"] is None else r["db_gpu_h"] / r["db_n"],
            "db_n": r["db_n"],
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
    aged = {s: v for s, v in species_mya.items() if v is not None and math.isfinite(v)}
    near = min(aged, key=aged.get)
    far = max(aged, key=aged.get)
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
{mya_label(species_mya[near])} million years ago (Mya) for {esc(SPECIES[near])}, up to {mya_label(species_mya[far]):,} Mya for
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


# --------------------------------------------------------------------------- weak hits
# "Can its weak hits be trusted?": the best hit's precision on the dark set, from
# data/weak_hits/weak_hits.parquet (seanome/2024-kmerseek-analysis,
# nextflow-runs/invertebrate-dark-set/weak-hits/). Every value on the site is the test
# half: kmerseek's setting was picked on the other half.
WEAK = None  # set in main() when data/weak_hits/ exists
WEAK_SPECIES = [("human", "human"), ("worm", "C. elegans"), ("yeast", "S. cerevisiae"),
                ("borrelia", "B. burgdorferi")]
WEAK_BANDS = [("le_0.001", "E ≤ 0.001"), ("0.001_1", "0.001 < E ≤ 1"), ("1_10", "1 < E ≤ 10")]
WEAK_SOURCE_WORDS = {"hmmer3_phmmer": "phmmer, default options, E ≤ 10",
                     "hmmer3_jackhmmer": "jackhmmer, 3 rounds (-N 3), E ≤ 10",
                     "mmseqs2_iterative": "MMseqs2, sensitivity 7, 3 rounds, E ≤ 10"}
WEAK_MIN_N = 30


def wilson(k: int, n: int, z: float = 1.959964) -> tuple:
    """95% Wilson interval of k right out of n."""
    if n == 0:
        return (None, None)
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return (max(0.0, c - h), min(1.0, c + h))


def load_weak(data: Path, src: dict):
    p = data / "weak_hits" / "weak_hits.parquet"
    if not p.exists():
        return None
    if not src.get("weak_hits_commit"):
        raise SystemExit("data/weak_hits/ exists but data/SOURCE.json has no weak_hits_commit; "
                         "re-run `make tables` so the weak-hit table is credited to its commit")
    return pl.read_parquet(p)


def weak_setting(src_name: str) -> str:
    """kmerseek's source name in the table (kmerseek:hp_lehninger2.k17.s1) in words."""
    m = re.fullmatch(r"kmerseek:(.+)\.k(\d+)\.s(\d+)", src_name)
    if not m:
        return WEAK_SOURCE_WORDS.get(src_name, src_name)
    return f"alphabet {m[1]}, k = {m[2]}, scaled {m[3]}"


def weak_cell(r: dict | None) -> dict | None:
    if r is None:
        return None
    lo, hi = wilson(r["right_strict"], r["n_judged"])
    return {"k": r["right_strict"], "n": r["n_judged"], "lo": lo, "hi": hi,
            "loose": r["right_loose"], "source": r["source"],
            "setting": weak_setting(r["source"]) if r["tool"] == "kmerseek"
            else WEAK_SOURCE_WORDS.get(r["tool"], r["source"])}


def weak_lookup(tool: str, species: str, qset: str, band: str) -> dict | None:
    if WEAK is None:
        return None
    r = WEAK.filter((pl.col("tool") == tool) & (pl.col("species") == species)
                    & (pl.col("query_set") == qset) & (pl.col("split") == "test")
                    & (pl.col("band") == band))
    if r.height > 1:
        raise SystemExit(f"weak_hits.parquet has {r.height} rows for {tool} {species} {qset} {band}")
    return weak_cell(r.row(0, named=True)) if r.height else None


def weak_json() -> dict:
    """tool -> species -> the leaderboard column's value: dark proteins, best hit at E 1-10."""
    if WEAK is None:
        return {}
    out: dict = {}
    for t in sorted(WEAK["tool"].unique().to_list()):
        for sp, _ in WEAK_SPECIES:
            c = weak_lookup(t, sp, "dark", "1_10")
            if c is not None:
                out.setdefault(t, {})[sp] = c
    return out


def weak_pct(c: dict | None) -> str:
    """'3.1% (24 of 770; 95% CI 2.0–4.6%)', grey under 30 judged hits."""
    if c is None:
        return '<span class="few">not run</span>'
    if c["n"] == 0:
        return '<span class="few">no judged hits (n = 0)</span>'
    txt = (f"{100 * c['k'] / c['n']:.1f}% ({c['k']:,} of {c['n']:,}; 95% CI "
           f"{100 * c['lo']:.1f}–{100 * c['hi']:.1f}%)")
    return f'<span class="few">{txt}</span>' if c["n"] < WEAK_MIN_N else txt


def weak_card_md(tool: str) -> list[str]:
    T = ["## Can its weak hits be trusted? {#weak-hits}", ""]
    if WEAK is None or tool not in set(WEAK["tool"].to_list()):
        T += ['<span class="few">Not run on the dark set.</span> The weak-hit test so far covers '
              "phmmer, jackhmmer, MMseqs2 (3 rounds) and kmerseek "
              "([how it was measured](../methods.html#weak-hits)).", ""]
        return T
    T += ["When this tool's best hit on a protein is weak, is it right? It was measured on the "
          "dark set of four species, each searched against Swiss-Prot without its own clade. "
          "Dark proteins have no phmmer, jackhmmer or MMseqs2 hit at E ≤ 1; placed proteins "
          "are the rest. A best hit is right when the target shares a Pfam family with the query "
          "and the hit covers a Pfam domain of that family on the query. n counts the best "
          "hits whose target has any Pfam family. Test half of the proteins only. Grey: "
          f"fewer than {WEAK_MIN_N} judged hits ([how it was measured](../methods.html#weak-hits)).", ""]
    for qset, words in (("dark", "Dark proteins"), ("placed", "Placed proteins")):
        T += [f"**{words}**, best hit right:", "",
              "| species | " + " | ".join(b for _, b in WEAK_BANDS) + " |",
              "|---|" + "---:|" * len(WEAK_BANDS)]
        for sp, name in WEAK_SPECIES:
            cells = [weak_pct(weak_lookup(tool, sp, qset, b)) for b, _ in WEAK_BANDS]
            T.append(f"| {name} | " + " | ".join(cells) + " |")
        T.append("")
    sett = {sp: (weak_lookup(tool, sp, "dark", "1_10") or {}).get("setting") for sp, _ in WEAK_SPECIES}
    if tool == "kmerseek":
        T += ["The kmerseek setting for each species was picked on the other half of the "
              "proteins, as the one with the highest share right at E 1–10 on dark proteins:", ""]
        T += [f"- {name}: {sett[sp]}" for sp, name in WEAK_SPECIES if sett[sp]] + [""]
        T += ["The pick is close to arbitrary: on the tune half no setting was ahead by more than "
              "two right hits, and in two species every setting had none, so the setting with the "
              "most judged hits was taken ([rule and numbers](https://github.com/seanome/"
              "2024-kmerseek-analysis/blob/olgabot/dark-set-weak-hit-accuracy/nextflow-runs/"
              "invertebrate-dark-set/weak-hits/README.md)).", ""]
    else:
        s = next((v for v in sett.values() if v), None)
        if s:
            T += [f"Setting in the dark-set run: {s}.", ""]
    loose = []
    for sp, name in WEAK_SPECIES:
        c = weak_lookup(tool, sp, "dark", "1_10")
        if c and c["n"]:
            loose.append(f"{name} {100 * c['loose'] / c['n']:.1f}% ({c['loose']:,} of {c['n']:,})")
    if loose:
        T += ["[PR 133](https://github.com/seanome/2024-kmerseek-analysis/pull/133)'s looser test counts a shared Pfam family or clan anywhere on the two "
              "proteins. By that test, on dark proteins at E 1–10:", ""]
        T += [f"- {x}" for x in loose] + [""]
    return T

def calculator(results: dict, compute: dict, rows: list[dict], s: dict) -> dict:
    """The cost calculator for one set of inputs: the same rules as calc() in app.js.

    A row is a tool and setting with a result for the filters. Its search cost scales in a
    straight line from the measured value per 1,000 queries: x N / 1000. It fits when that
    cost is at most the budget. The database build is per recorded database, not scaled.
    """
    key = "|".join([s["truth"], s["calls"], s["species"], s["axis"], s["stratum"]])
    block = results.get(key, {})
    f = s["n"] / 1000
    out = []
    for r in rows:
        cell = block.get(f'{r["tool"]}|{r["setting"]}')
        if cell is None or (len(cell) > 4 and cell[4] == "na"):
            continue
        c = compute.get(f'{r["tool"]}|{r["setting"]}|{s["species"]}')
        if c is None or c["cpu_h_per_1000"] is None:
            out.append({"tool": r["tool"], "setting": r["setting"], "measured": False})
            continue
        usd = (c["cpu_h_per_1000"] * s["r_cpu"] + (c["gpu_h_per_1000"] or 0) * s["r_gpu"]) * f
        db = None if c["db_cpu_h_per_db"] is None else \
            c["db_cpu_h_per_db"] * s["r_cpu"] + (c["db_gpu_h_per_db"] or 0) * s["r_gpu"]
        out.append({"tool": r["tool"], "setting": r["setting"], "measured": True,
                    "core_h": c["cpu_h_per_1000"] * f, "gpu_h": (c["gpu_h_per_1000"] or 0) * f,
                    "usd": usd, "wall_h": c["wall_h_per_1000"] * f, "cores": c["cores"],
                    "fits": usd <= s["budget"],
                    "db_core_h_per_db": c["db_cpu_h_per_db"], "db_gpu_h_per_db": c["db_gpu_h_per_db"],
                    "db_usd_per_db": db})
    return {"inputs": {k: s[k] for k in ("n", "budget", "r_cpu", "r_gpu", "truth", "calls", "species",
                                         "axis", "stratum")},
            "scaling": SCALING, "rows": out,
            "fit": sorted({f'{x["tool"]}|{x["setting"]}' for x in out if x.get("fits")})}


# --------------------------------------------------------------------------- pages

def key_line(tools_used: set[str]) -> str:
    """One line above Table 1: the kind colours and the marks inside the table."""
    kinds = "".join(f'<span class="item"><span class="kind k-{k}" aria-hidden="true"></span>{esc(SHORT_KIND[k])}</span>'
                    for k in KINDS if any(ALL_TOOLS[t]["kind"] == k for t in tools_used))
    return (f'<div class="legend keyline" aria-label="Key to Table 1">{kinds}'
            '<span class="item"><span class="nr" aria-hidden="true">×</span> not run</span>'
            '<span class="item"><span class="tag warn">graded on its own models</span></span></div>')


def page_leaderboard(meta_json: str, src: dict, n_queries: int, tools_used: set[str], dd: dict, tested: str,
                     figs: str = "", besthit: str = "") -> str:
    body = f"""
<h1>{SITE}</h1>
<p class="lede">Which tool puts the known domains and features of human proteins in the right
place, and what does it cost?</p>
{tested}
<p>Open a gene group: <a href="gene-group-immune.html" data-keep-filters aria-label="Immune genes">Immune genes →</a> ·
<a href="gene-group-toxin.html" data-keep-filters aria-label="Toxins">Toxins →</a>.
<a href="gene-groups.html">Membership, evidence and available scores</a>.</p>
<p class="verdict" id="verdict" aria-live="polite"></p>
<p id="gene-group-note" class="axisnote" aria-live="polite"></p>
<details class="choices" id="choices">
<summary><span class="choices-label">Change what is ranked</span>
<span class="choices-now" id="filtersummary"></span></summary>
<form class="filters" id="filters-form" onsubmit="return false" aria-label="Filters">
<div id="filters"></div>
<p class="axisnote">Protein subsets are scored one at a time. Selecting one clears the other subset filters.</p>
</form>
<div class="prices" aria-label="Prices used for the cost column">
<span class="pricehead">Prices for the estimated cost {term_btn("cost", "prices")}</span>
<label>r_cpu, USD per CPU-hour <input id="r_cpu" type="number" min="0" step="0.001" inputmode="decimal"></label>
<label>r_gpu, USD per GPU-hour <input id="r_gpu" type="number" min="0" step="0.01" inputmode="decimal"></label>
<span class="muted">Default prices are AWS on-demand rates for US East (N. Virginia), Linux, read
2026-10-15 from the <a href="{PRICE_PAGE}">EC2 on-demand price page</a> (<a href="{PRICE_FILE}">its
price file</a>). CPU: a c7i.large costs $0.08925 per hour for 2 vCPU, so $0.044625 per CPU-hour.
GPU: a g5.xlarge with one NVIDIA A10G costs $1.006 per hour.</span>
</div>
</details>
<figure class="lbfig">
<figcaption><b>Table 1.</b> <span id="rankline">Tools ranked by Fmax, highest first, best setting of each tool.</span>
<span id="count"></span>
<span class="tablebtns"><button type="button" class="chip" id="viewbtn">Show every setting</button>
<button type="button" class="chip" id="colbtn" aria-pressed="false">More columns</button></span></figcaption>
{key_line(tools_used)}
<p class="fewnote"><span class="sw">0.123</span> Grey numbers: the subset has fewer than 30 true instances, so one or two calls swing the score.</p>
<div class="tablebox"><table class="lb" id="lb"><thead><tr></tr></thead><tbody></tbody></table></div>
</figure>
<details class="key"><summary>The marks and colours in Table 1, in full</summary>
{legend_kinds(tools_used)}
<div class="legend">
<span class="item"><span class="nr" aria-hidden="true">×</span> not run: no row in the results table for these filters</span>
<span class="item"><i>not measured</i>: the search ran, but no task record holds its cost</span>
<span class="item"><i>no correct calls</i>: no call was correct, so there is no median IoU</span>
<span class="item"><i>correct calls only on single residues</i>: Fmax is above 0, but every correct
call is on a one-residue annotation, where an IoU says nothing about where the ends are</span>
<span class="item"><span class="tag">needs 3D structure prediction</span> <span class="tag">needs GPU</span>
what the tool needs besides the sequence</span>
<span class="item"><span class="tag warn">graded on its own models</span> hmmscan under the Pfam truth
set: Pfam's domains are defined by the models hmmscan runs, so read its row as an upper limit</span>
<span class="item">Each row shows a tool's best setting for the column it is sorted by;
"+N more settings" opens the rest. Click a column name to sort; rows with no value sort last.</span>
<span class="item">Cost and core-hours are measured on Stanford's Sherlock cluster, from the run's own task records {term_btn("measured", "key")}</span>
</div>
</details>
{besthit}<p class="prose oneline">In plain words: <b>Fmax</b> asks whether a tool finds the real domains
without adding wrong ones. <b>AUPRC</b> asks whether its correct calls stay at the top of its list.
<b>Median IoU</b> asks how well the ends of its right calls line up with the real domain. All run
0 to 1, and higher is better. Hover or tap a <b>?</b> for more, or see
<a href="explainers.html">How the scores work</a>, which works each through on a made-up protein.</p>
<p class="prose oneline">Each tool searched {n_queries:,} human proteins, most from chromosome 6, against one
relative's proteome and copied its annotations (<a href="methods.html#data">which proteins</a>).</p>
<p class="prose oneline">Estimated cost per 50k proteins (20k protein-coding genes, 2.5 isoforms/gene) = 50 × (core-hours × r_cpu + GPU-hours × r_gpu), using hours per 1,000 queries,
for the search alone (<a href="methods.html#cost">how cost is counted</a>).</p>
<details class="prose"><summary>How to choose between Fmax and AUPRC, and raw against dedup</summary>
<p>Fmax is the score at the single best cutoff on the tool's own score, protein by protein: use it
when you will keep every call above one cutoff. AUPRC sums precision over every cutoff, counting
each call: use it when you will rank calls and read down the list. The two can rank tools in
opposite orders, because AUPRC pools every call of every protein while Fmax averages protein by
protein. A domain reported many times counts against both. Dedup merges those copies; for phmmer against zebrafish (Pfam) it moves Fmax from
{dd['raw_fmax']:.3f} to {dd['dedup_fmax']:.3f} and AUPRC from {dd['raw_auprc']:.3f} to
{dd['dedup_auprc']:.3f}. Definitions: <a href="methods.html#dedup">Methods</a>.</p></details>
{figs}
<script type="application/json" id="lb-data">{meta_json}</script>
<script src="assets/app.js"></script>
"""
    return layout(SITE, "leaderboard", body, src, head='<script defer src="assets/figures.js"></script>',
                  description="Protein annotation tools ranked by Fmax, AUPRC and boundary accuracy, with measured cost.")


def page_cost(meta_json: str, src: dict, n_queries: int, tools_used: set[str]) -> str:
    # Colour and shape name the tool; filled or open is the budget. So each tool's key shows
    # its marker both ways, and fill is never read as part of the tool.
    def pair(shape, color):
        return svg_marker(shape, color) + svg_marker(shape, color, False)
    legend = []
    for kind, k in KINDS.items():
        for t, info in TOOLS.items():
            if info["kind"] != kind or t not in tools_used:
                continue
            if t == "kmerseek":
                for alpha, shape in KMERSEEK_SHAPES.items():
                    legend.append(f'<span class="item">{pair(shape, f"var(--k-{kind})")}kmerseek, {esc(alpha)}</span>')
            else:
                legend.append(f'<span class="item">{pair(info["shape"], f"var(--k-{kind})")}{esc(info["name"])}</span>')
    # Tools whose "database build" includes the query side (the human proteins), which grows
    # with the number of proteins. Read from hardware.parquet's targets.
    query_side = []
    if HW is not None:
        qs = HW.filter(pl.col("target").str.starts_with("human") & (pl.col("setting") == "database build")
                       & (pl.col("gpus_allocated") > 0))
        query_side = sorted({TOOLS[t]["name"] for t in qs["tool"].unique().to_list() if t in TOOLS})
    qs_words = "".join(
        f" {name}'s database build includes one GPU task that converts the human query proteins. "
        "That step grows with the number of proteins. The run's table sums it with the builds for "
        f"the relatives, so it is not in {name}'s search cost or the budget." for name in query_side)
    body = f"""
<h1>Compare two columns</h1>
<p class="lede">Any two columns of the leaderboard, drawn against each other: a score against
what the search cost, or one score against another. Enter how many proteins you have and what
you can spend, and the figure shows which tools fit.</p>
<section class="calc" id="calc" aria-label="Cost calculator">
<div class="prices">
<label>Proteins to annotate <input id="calc_n" type="number" min="1" step="1" inputmode="numeric"></label>
<label>Budget, USD <input id="calc_budget" type="number" min="0" step="any" inputmode="decimal"></label>
<label>Price per CPU-hour, USD <input id="r_cpu" type="number" min="0" step="0.001" inputmode="decimal"></label>
<label>Price per GPU-hour, USD <input id="r_gpu" type="number" min="0" step="0.01" inputmode="decimal"></label>
</div>
<p class="muted calcnote">{esc(SCALING)} Costs are for searching your proteins against one relative's
proteome; the budget counts the search only. The default prices are AWS on-demand, US East (N. Virginia),
Linux, from AWS's <a href="{PRICE_FILE}">public price file</a> published 2026-10-12 and read 2026-10-15
(<a href="{PRICE_PAGE}">price page</a>). CPU: $0.044625 per CPU-hour (a c7i.large, $0.08925 per hour for 2 vCPU).
GPU: $1.006 per GPU-hour (a g5.xlarge with one NVIDIA A10G). Both can be changed.</p>
</section>
<div class="axispick" id="axispick" aria-label="Columns on the axes"></div>
<p id="gene-group-note" class="axisnote" aria-live="polite"></p>
<details class="choices" id="choices">
<summary><span class="choices-label">Change what is plotted</span>
<span class="choices-now" id="filtersummary"></span></summary>
<form class="filters" id="filters-form" onsubmit="return false" aria-label="Filters">
<div id="filters"></div>
<p class="axisnote">Protein subsets are scored one at a time. Selecting one clears the other subset filters.</p>
</form>
</details>
<figure>
<figcaption><b>Figure 3.</b> <span id="plotcaption"></span> One marker per tool and setting:
<span id="filterline"></span> <span id="fitline"></span> Hover or focus a marker to see its row; click it to open the tool's card.</figcaption>
<div class="legend" aria-label="Key to Figure 3">
{"".join(legend)}
<span class="item">{svg_marker("circle", "var(--ink)")} filled: search fits the budget</span>
<span class="item">{svg_marker("circle", "var(--ink)", False)} open: search costs more than the budget</span>
<span class="item" id="nocost-key"><svg width="14" height="14" viewBox="0 0 14 14" aria-hidden="true"><circle cx="7" cy="7" r="5.5" fill="var(--surface)" stroke="var(--ink)" stroke-width="1.6" stroke-dasharray="2 2"/></svg> dashed outline: cost not measured</span>
<span class="item" id="budget-key"><svg width="22" height="16" aria-hidden="true"><rect x="1" y="1" width="20" height="14" class="overbudget"/></svg> shaded: more than the budget</span>
<span class="item" id="frontier-key"><svg width="28" height="10" aria-hidden="true"><line x1="1" y1="5" x2="27" y2="5" stroke="var(--ink)" stroke-width="1.6"/></svg>
<span id="frontier-words">no other tool is both cheaper and better</span></span>
</div>
<div class="plotbox" id="plot"></div>
</figure>
<p id="notplotted" class="prose muted"></p>
<h2 id="per-tool">Each tool at this size and budget</h2>
<p class="prose muted">One row per tool, for the filters above. Search cost is for your proteins against
one relative; where a tool has several settings, the row gives the cheapest and the dearest. Building a
relative's database is paid once per relative, not per protein, so it is shown on its own and is not in
the budget. "No build in the run's records" means the run's task records hold no build for that
tool. Either it reads the relative's FASTA file directly, or its database was reused from an earlier
run.{esc(qs_words)} Core-hours are reserved cores times wall time, each priced as one
CPU-hour.</p>
<div class="tablebox"><table class="lb calc-table" id="calc-table"></table></div>
<p><button type="button" class="chip" id="calc-json">Download these inputs and outputs as JSON</button>
<span class="muted">The same numbers for the default inputs are in <a href="cost.html.json">cost.html.json</a>, under "data", then "calculator".</span></p>
<p class="prose muted">Colour is the kind of method; within a kind, marker shape is the tool, and for
kmerseek the alphabet. Core-hours, cost and wall-clock time start from the value measured on
Stanford's Sherlock cluster per 1,000 queries for searching one relative. That value is the mean
over the relatives each tool searched. The page scales it to the number of proteins entered above. Peak RAM is the largest memory any one search task used. Wall-clock
time is on the cores each tool was given (between 4 and 16; hover a marker for the number), so it
can rank tools differently from core-hours. The database build is the mean over the builds the run's task records
hold; a database reused from an earlier run left no record. Definitions:
<a href="methods.html#cost">Methods</a>.</p>
<script type="application/json" id="lb-data">{meta_json}</script>
<script src="assets/app.js"></script>
"""
    return layout("Compare two columns", "cost", body, src,
                  description="Any two leaderboard columns against each other: Fmax, AUPRC or median IoU "
                              "against measured core-hours, cost, wall-clock time, peak RAM or database build time.")


def fnum(x, d=3):
    return f"{x:.{d}f}"


def best_by(res: pl.DataFrame, **filt) -> pl.DataFrame:
    q = res
    for k, v in filt.items():
        q = q.filter(pl.col(k) == v)
    return q


def strong_weak(comparisons: list) -> tuple[list, list]:
    """From comparisons sorted best margin first: the two strongest, and the two weakest
    (weakest first), never repeating a stratum already listed as strong."""
    return comparisons[:2], list(reversed(comparisons[max(2, len(comparisons) - 2):]))


def card_numbers(tool: str, res: pl.DataFrame, comp: pl.DataFrame) -> dict:
    """Strong and weak subsets, cost and the three questions, all read from the tables."""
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
    out["strong"], out["weak"] = strong_weak(comparisons)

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


def card_markdown(tool: str, nums: dict, src: dict, fm_rows: list[dict] | None = None) -> tuple[str, str]:
    """The card as Markdown, in two parts: what a reader choosing a tool needs first (the
    one-line description, "Will it work for you?", best Fmax and cost, strong and weak
    subsets), and the rest. The HTML card puts its figure and the claims between them."""
    t = TOOLS[tool]
    sp_name = SPECIES[nums["species"]]
    where = ("Pfam truth set, raw calls, no relative (hmmscan searches the Pfam models)"
             if nums["species"] == "all" else DEFAULT_WORDS)
    first = nums["compares"].split(". ")[0].rstrip(".") + "."
    T = [f"# {t['name']}", "", first, "", "## Will it work for you?", ""]
    T += questions(tool, nums)
    T += ["", "## Best Fmax and cost", ""]
    ch = nums.get("cost_here")
    if "best_setting" not in nums:
        T += ["Not run under the Pfam truth set for this relative.", ""]
    else:
        b = nums["best_all"]
        bs = nums["best_setting"]
        line = (f"Under the {where}, its best setting is {setting_label(tool, bs)} (`{bs}`): Fmax "
                f"{fnum(b['fmax'])} over {b['n_truth_instances']:,} true instances.")
        if ch:
            cost = ch["cpu_h_per_1000_queries"] * R_CPU + ch["gpu_h_per_1000_queries"] * R_GPU
            line += (f" Searching costs about ${cost:.3g} per 1,000 queries "
                     f"({ch['cpu_h_per_1000_queries']:.3g} core-hours), "
                     + ("for scanning Pfam's models." if nums["species"] == "all" else "for each relative searched."))
        else:
            line += " Its search cost was not measured."
        T += [line, ""]
    T += ["## Known failure modes", ""]
    mine = [r for r in (fm_rows or []) if tool in r["shown_on_cards"]]
    if mine:
        for r in mine:
            src_links = "; ".join(f"[{ev['source']}]({ev['url']})" for ev in r["evidence"])
            T += [f"- {' '.join(r['finding'].split())} The number: {r['number'] if r['number'] is not None else r['number_note']}. "
                  f"Status: {r['status']}. What to do: {' '.join(r['what_to_do'].split())} Source: {src_links}."]
        T += [""]
    else:
        T += ["None recorded yet.", ""]
    T += ["## Where it is strong and weak", ""]
    if "best_setting" not in nums:
        T += ["Not run under the Pfam truth set for this relative.", ""]
    else:
        T += ["Each line compares this setting with the best setting of any other tool on the same "
              "subset of the proteins, so the other tool's setting can change from line to line. "
              f"Only subsets with at least {MIN_N} true instances are compared.", ""]

        def lines(cs):
            return [f"- {stratum_words(c['axis'], c['stratum'])}: Fmax {fnum(c['fmax'])} "
                    f"(n = {c['n']:,}); best other: {TOOLS[c['other_tool']]['name']}, "
                    f"{setting_label(c['other_tool'], c['other_setting'])}, {fnum(c['other_fmax'])}."
                    for c in cs]
        if nums["strong"]:
            T += ["Where it is closest to, or furthest ahead of, the best other tool:", ""] + lines(nums["strong"]) + [""]
        if nums["weak"]:
            T += ["Where it is furthest behind the best other tool:", ""] + lines(nums["weak"]) + [""]
        if not nums["strong"] and not nums["weak"]:
            T += ["No other tool was scored on the same subsets, so no comparison: not run.", ""]
        if "sp_best" in nums:
            sb, sw = nums["sp_best"], nums["sp_worst"]
            T += [f"Swiss-Prot features, raw calls, {sp_name}, setting {setting_label(tool, nums['sp_setting'])}: "
                  f"best feature type {FEATURE_WORDS.get(sb['stratum'], sb['stratum'])}, Fmax "
                  f"{fnum(sb['fmax'])} (n = {sb['n_truth_instances']:,}); worst "
                  f"{FEATURE_WORDS.get(sw['stratum'], sw['stratum'])}, Fmax {fnum(sw['fmax'])} "
                  f"(n = {sw['n_truth_instances']:,}).", ""]
        else:
            T += ["Swiss-Prot feature types: not run.", ""]
    T += weak_card_md(tool)

    L = ["## What it compares", "", nums["compares"], "", "## What it needs", ""]
    for k, v in t["needs"].items():
        L.append(f"- {k}: {'yes' if v else 'no'}")
    L += ["", "## Reference searched", "", t["reference"], "",
          "## How to read its score", "", t["score"], ""]
    L += ["## Caveats of how this run was set up {#caveats}", ""]
    L += [f"- {f}" for f in t["caveats"]]
    L.append("")

    L += ["## Cost per 1,000 queries", ""]
    if ch:
        gpu = ch["gpu_h_per_1000_queries"]
        cost = ch["cpu_h_per_1000_queries"] * R_CPU + gpu * R_GPU
        target = ("scanning Pfam's models" if nums["species"] == "all"
                  else f"searching one relative (mean over the {ch['n_relatives']} relatives it searched)")
        L += [f"Setting `{nums['best_setting']}`, {target}: {ch['cpu_h_per_1000_queries']:.3g} "
              f"core-hours reserved per 1,000 queries ({ch['cores']} cores for the task's wall time), "
              f"measured on Sherlock. Peak memory {ch['peak_rss_gb']:.1f} GB. That is about ${cost:.3g} "
              f"at ${R_CPU:.6g} per CPU-hour."]
        if ch["db_cpu_h"] is not None:
            # The trace names no GPU model; the node SLURM ran the task on does (see Hardware).
            hbg = hardware_summary(HW, tool, nums.get("best_setting"), build=True)
            gname = ("1 GPU per task: " + ", ".join(g["value"] for g in hbg["gpu_models"])
                     if hbg.get("gpu_models") else ch["db_gpu_type"])
            gtxt = (f", plus {ch['db_gpu_h']:.3g} GPU-hours ({gname})" if ch["db_gpu_h"] else "")
            L += [f"Building its databases took {ch['db_cpu_h']:.3g} core-hours over {ch['db_n']} "
                  f"database{'s' if ch['db_n'] != 1 else ''}{gtxt}. A database is built once and reused, "
                  "so this is not in the per-query cost."]
            if ch["db_n"] != ch["n_relatives"] and nums["species"] != "all":
                L += [f"This covers the {ch['db_n']} database builds the task records hold; the search "
                      f"used {ch['n_relatives']} relatives."]
        else:
            L += [f"Building its databases for setting `{nums['best_setting']}`: not measured (no task "
                  "record holds a database build for this tool and setting)."]
        L += [""]
    elif "best_setting" in nums:
        L += [f"Setting `{nums['best_setting']}`: not measured (no task record holds its search).", ""]
    else:
        L += ["Not run.", ""]
    L += ["The per-query cost counts the search only. The run recorded cost per tool and setting, "
          "summed over all relatives, so the cost for one relative is the mean.", ""]

    L += ["## Hardware", ""]
    hs = hardware_summary(HW, tool, nums.get("best_setting"), build=False)
    hb = hardware_summary(HW, tool, nums.get("best_setting"), build=True)
    L += [hardware_words(hs, f"the search (setting `{nums.get('best_setting')}`, every task)"), ""]
    L += [hardware_words(hb, "the database build"), ""]
    if HW_PROV:
        L += [f"Sources, read {HW_PROV['read_on']}: the partition is the `queue` column of the run's "
              "Nextflow traces. The traces have no `hostname` column, so the node is the one SLURM's job "
              "record (`sacct`) gives for the trace's job id. CPU and GPU are that node's features in SLURM "
              f"(`scontrol show node`: CPU_MNF, CPU_SKU, GPU_SKU), named as on Sherlock's [node features page]"
              f"({NODE_FEATURES_PAGE}). Partition hns is owned by a research group, and Sherlock's "
              f"[tech specs page]({TECH_SPECS_PAGE}) lists no CPU models for such partitions. "
              "Script: `scripts/read_hardware.py`.", ""]

    L += ["## Licence", "",
          f"- Licence: {t['licence']} ([source]({t['licence_url']}))",
          f"- Commercial use allowed: {t['commercial']}", ""]

    settings = sorted({r["setting"] for r in nums.get("all_settings", [])}, key=lambda st: setting_key(tool, st))
    if settings:
        L += ["## Settings in the table", ""]
        L += [f"- {setting_label(tool, st)} (`{st}`): {setting_words(tool, st)}" for st in settings]
        L += [""]
    L += ["## Version, container, command", "",
          f"- Version: {t['version']}", f"- Container: `{t['container']}`", "",
          "```bash", t["command"], "```", "", t["command_note"], "",
          f"Tool id `{tool}`. Numbers from {src['repo']} commit `{src['commit'][:8]}`.", ""]
    return "\n".join(T) + "\n", "\n".join(L) + "\n"


def card_figure(tool: str, nums: dict, res: pl.DataFrame) -> str:
    """Figure 2 of a card: Fmax by identity bin and by region length bin, this tool's best
    setting against the best other tool in each bin, on one shared 0-to-max axis."""
    if "best_setting" not in nums:
        return ""
    base = dict(truth_set="pfam", calls="raw", species=nums["species"])
    others = res.filter(pl.col("tool") != tool)
    groups = [("identity", "% identity to the closest same-family domain", [v for v, _ in IDENTITY]),
              ("feature_length_bin", "length of the annotated region",
               [v for v, _ in LENGTH_SHORT + LENGTH_DOMAIN] + ["whole_protein"])]
    rows, few = [], []
    for axis, title, order in groups:
        mine = {r["stratum"]: r for r in best_by(res, tool=tool, setting=nums["best_setting"],
                                                stratum_axis=axis, **base).iter_rows(named=True)}
        g = []
        for st in order:
            r = mine.get(st)
            if r is None:
                continue
            if r["n_truth_instances"] < MIN_N:
                few.append(STRATUM_WORDS[axis].get(st, st))
                continue
            o = best_by(others, stratum_axis=axis, stratum=st, **base)
            ob = o.sort(["fmax", "tool", "setting"], descending=[True, False, False]).row(0, named=True) if o.height else None
            g.append((st, r, ob))
        if g:
            rows.append((title, axis, g))
    if not rows:
        return ""
    vals = [r["fmax"] for _, _, g in rows for _, r, _ in g] + [ob["fmax"] for _, _, g in rows for _, _, ob in g if ob]
    xmax = max(0.1, math.ceil(max(vals) * 10) / 10)
    # Drawn at about phone width, so its 11-12 px text stays that size on a phone.
    W, L, R, top = 360, 104, 122, 8
    px = lambda v: L + v / xmax * (W - L - R)  # noqa: E731
    color = f"var(--k-{TOOLS[tool]['kind']})"
    parts, y = [], top
    for title, axis, g in rows:
        y += 14
        parts.append(f'<text x="0" y="{y}" class="cf-h">{esc(title)}</text>')
        y += 2
        for st, r, ob in g:
            y += 20
            lab = "none in relative" if st == "no_homolog" else STRATUM_WORDS[axis].get(st, st)
            parts.append(f'<line x1="{L}" x2="{W - R}" y1="{y}" y2="{y}" class="cf-row"/>')
            parts.append(f'<text x="{L - 6}" y="{y + 4}" text-anchor="end" class="cf-l">{esc(lab)}</text>')
            if ob:
                oname = TOOLS[ob["tool"]]["name"]
                parts.append(f'<path d="M{px(ob["fmax"]):.1f},{y - 5} l5,5 l-5,5 l-5,-5 z" class="cf-o">'
                             f'<title>best other tool: {esc(oname)}, {esc(setting_label(ob["tool"], ob["setting"]))}, Fmax {ob["fmax"]:.3f}</title></path>')
                parts.append(f'<text x="{W - R + 6}" y="{y + 4}" class="cf-n">{esc(oname)}</text>')
            parts.append(f'<circle cx="{px(r["fmax"]):.1f}" cy="{y}" r="5" fill="{color}" stroke="var(--surface)" stroke-width="1">'
                         f'<title>{esc(TOOLS[tool]["name"])}: Fmax {r["fmax"]:.3f}, n = {r["n_truth_instances"]:,}</title></circle>')
        y += 14
    axis_y = y
    step = 0.1 if xmax <= 0.6 else 0.2
    ticks = [round(k * step, 1) for k in range(int(round(xmax / step)) + 1)]
    for tk in ticks:
        parts.append(f'<line x1="{px(tk):.1f}" x2="{px(tk):.1f}" y1="{top + 20}" y2="{axis_y}" class="cf-grid"/>')
        parts.append(f'<text x="{px(tk):.1f}" y="{axis_y + 14}" text-anchor="middle" class="cf-t">{tk:g}</text>')
    parts.append(f'<text x="{(L + W - R) / 2}" y="{axis_y + 30}" text-anchor="middle" class="cf-l">Fmax (higher is better)</text>')
    H = axis_y + 38
    other_mark = '<svg width="14" height="14" aria-hidden="true"><path d="M7,2 l5,5 l-5,5 l-5,-5 z" class="cf-o"/></svg>'
    mine_mark = f'<svg width="14" height="14" aria-hidden="true"><circle cx="7" cy="7" r="5" fill="{color}"/></svg>'
    note = (f' Left out, under {MIN_N} true instances: {esc(", ".join(few))}.' if few else "")
    where = ("Pfam truth set, raw calls, no relative" if nums["species"] == "all"
             else "Pfam truth set, raw calls, zebrafish as the relative")
    return f"""<figure class="cardfig">
<figcaption><b>Figure 2.</b> Where {esc(TOOLS[tool]['name'])} is ahead and behind: its Fmax on each subset of the
proteins, against the best other tool on that subset ({where}; its best setting,
{esc(setting_label(tool, nums['best_setting']))}).{note}</figcaption>
<div class="legend"><span class="item">{mine_mark}{esc(TOOLS[tool]['name'])}</span>
<span class="item">{other_mark}best other tool on that subset, named at the right</span></div>
<svg class="cf" viewBox="0 0 {W} {H}" role="img" aria-label="Fmax by subset for {esc(TOOLS[tool]['name'])} and the best other tool">{"".join(parts)}</svg>
</figure>"""


# --------------------------------------------------------------------------- figures 11-14
# Data steps: each shapes one table for one draw function in figures.py.

def series_cols(df: pl.DataFrame) -> pl.DataFrame:
    """Add name, label, kind, shape and a sort rank for each (tool, setting), as Table 1
    shows them: kind of method first, then tool, then kmerseek alphabet size and k."""
    def shape(t, s):
        m = KMER_SETTING.fullmatch(s)
        return KMERSEEK_SHAPES.get(m[1], "circle") if t == "kmerseek" and m else TOOLS[t]["shape"]
    keys = sorted(df.select("tool", "setting").unique().iter_rows(),
                  key=lambda ts: (list(KINDS).index(TOOLS[ts[0]]["kind"]), list(TOOLS).index(ts[0]),
                                  setting_key(*ts)))
    info = pl.DataFrame([{"tool": t, "setting": s, "name": TOOLS[t]["name"], "label": setting_label(t, s),
                          "kind": TOOLS[t]["kind"], "shape": shape(t, s), "rank": i}
                         for i, (t, s) in enumerate(keys)])
    return df.join(info, on=["tool", "setting"], how="left")


# The one kmerseek setting every figure draws in full: its best Fmax on the leaderboard's
# default view (Pfam truth set, raw calls, zebrafish, all proteins), the setting its tool
# card reports. Set in main() from the table; one setting across Figures 11-17 so they can
# be compared, and not picked per figure on the figure's own numbers.
KMER_PICK: str | None = None


def kmerseek_pick(res: pl.DataFrame) -> str | None:
    q = res.filter((pl.col("tool") == "kmerseek") & (pl.col("truth_set") == "pfam") & (pl.col("calls") == "raw")
                   & (pl.col("species") == "zebrafish") & (pl.col("stratum_axis") == "all"))
    return q.sort(["fmax", "setting"], descending=[True, False])["setting"][0] if q.height else None


def best_kmerseek_setting(q: pl.DataFrame) -> str | None:
    """KMER_PICK when the rows hold it, else kmerseek's setting with the highest mean Fmax."""
    k = q.filter(pl.col("tool") == "kmerseek").group_by("setting").agg(pl.col("fmax").mean())
    if KMER_PICK in k["setting"].to_list():
        return KMER_PICK
    return k.sort(["fmax", "setting"], descending=[True, False])["setting"][0] if k.height else None


def distance_table(res: pl.DataFrame) -> pl.DataFrame:
    """Figure 11: Pfam truth set, raw calls, all proteins, one row per tool, setting and
    relative searched (hmmscan searches no relative and is left out). A relative with no
    divergence time (E. coli: TimeTree 5 has none for human and a bacterium) has no place on the
    x axis and is left out; no_age_relatives() names it for the caption."""
    q = res.filter((pl.col("truth_set") == "pfam") & (pl.col("calls") == "raw") & (pl.col("stratum_axis") == "all")
                   & (pl.col("species") != "all") & pl.col("fmax").is_not_null()
                   & pl.col("species_mya").is_not_null())
    ks = best_kmerseek_setting(q)
    return (series_cols(q).with_columns(
        pl.col("species").replace_strict(SPECIES).alias("organism"), pl.col("species_mya").alias("mya"),
        pl.col("n_truth_instances").alias("n"),
        ((pl.col("tool") != "kmerseek") | (pl.col("setting") == ks)).alias("highlight"))
        .select("tool", "setting", "name", "label", "kind", "shape", "highlight", "organism", "mya", "fmax", "n", "rank")
        .sort("rank", "mya"))


def no_age_relatives(res: pl.DataFrame) -> list[str]:
    """Relatives searched that have no divergence time from human in the tables."""
    q = res.filter((pl.col("species") != "all") & pl.col("species_mya").is_null())
    return [SPECIES[s] for s in sorted(q["species"].unique().to_list())]


def identity_table(res: pl.DataFrame, species: str = "zebrafish") -> pl.DataFrame:
    """Figure 12: Pfam truth set, raw calls, one relative, one row per tool, setting and identity bin."""
    order = [v for v, _ in IDENTITY]
    q = res.filter((pl.col("truth_set") == "pfam") & (pl.col("calls") == "raw") & (pl.col("species") == species)
                   & (pl.col("stratum_axis") == "identity") & pl.col("fmax").is_not_null())
    ks = best_kmerseek_setting(q)
    return (series_cols(q).with_columns(
        pl.col("stratum").alias("bin"),
        pl.col("stratum").replace_strict({v: ("no same-family domain" if v == "no_homolog" else w)
                                          for v, w in IDENTITY}).alias("bin_label"),
        pl.col("stratum").replace_strict({v: i for i, v in enumerate(order)}).alias("bin_order"),
        (pl.col("stratum") != "no_homolog").alias("joined"),
        pl.col("n_truth_instances").alias("n"),
        (pl.col("n_truth_instances") >= MIN_N).alias("enough"),
        ((pl.col("tool") != "kmerseek") | (pl.col("setting") == ks)).alias("highlight"))
        .select("tool", "setting", "name", "label", "kind", "shape", "highlight", "bin", "bin_label", "bin_order",
                "joined", "fmax", "n", "enough", "rank", pl.lit(MIN_N).alias("min_n"))
        .sort("rank", "bin_order"))


# The feature types Figure 13 asks for, in this order, with the Swiss-Prot feature key each
# is read from. Signal peptides and disordered regions are not bins of results.parquet;
# their panels say so instead of borrowing another bin (REGION is every "region of
# interest", not only disordered ones).
FEATURE_PANELS = [("SIGNAL", "signal peptide"), ("TRANSMEM", "membrane-spanning segment"),
                  ("ZN_FING", "zinc finger"), ("COILED", "coiled coil"), ("REPEAT", "repeat"),
                  ("DOMAIN", "domain"), ("DISORDERED", "disordered region")]


def feature_table(res: pl.DataFrame, species: str = "zebrafish") -> pl.DataFrame:
    """Figure 13: Swiss-Prot truth set, raw calls, one relative; per feature type, each tool's
    best setting there."""
    q = res.filter((pl.col("truth_set") == "swissprot") & (pl.col("calls") == "raw") & (pl.col("species") == species)
                   & (pl.col("stratum_axis") == "feature_type") & pl.col("fmax").is_not_null())
    q = series_cols(q)
    ks = best_kmerseek_setting(q)
    q = q.filter((pl.col("tool") != "kmerseek") | (pl.col("setting") == ks))
    n_set = q.group_by("tool", "stratum").agg(pl.col("setting").n_unique().alias("n_settings"))
    q = q.join(n_set, on=["tool", "stratum"], how="left")
    frames = []
    for i, (key, word) in enumerate(FEATURE_PANELS):
        g = q.filter(pl.col("stratum") == key)
        if g.height == 0:
            frames.append(pl.DataFrame({"panel": [key], "panel_label": [word], "panel_order": [i], "measured": [False]}))
            continue
        g = (g.sort(["fmax", "setting"], descending=[True, False]).group_by("tool", maintain_order=True).first()
             .sort("rank"))
        frames.append(g.select(pl.lit(key).alias("panel"), pl.lit(word).alias("panel_label"),
                               pl.lit(i).alias("panel_order"), pl.lit(True).alias("measured"), "tool", "setting",
                               "name", "label", "kind", "fmax", pl.col("n_truth_instances").alias("n"),
                               "n_settings"))
    return pl.concat(frames, how="diagonal_relaxed")


def pr_points_table(tool: str, nums: dict, res: pl.DataFrame) -> pl.DataFrame:
    """Figure 14 of a card: the tool's best setting, Pfam, raw, its relative; precision and
    recall at the Fmax cutoff for all proteins and each identity and length bin with at
    least MIN_N true domains."""
    base = dict(tool=tool, setting=nums["best_setting"], truth_set="pfam", calls="raw", species=nums["species"])
    rows = []
    for axis, group in (("all", "all"), ("identity", "identity"), ("feature_length_bin", "length")):
        for r in best_by(res, stratum_axis=axis, **base).iter_rows(named=True):
            if axis != "all" and r["n_truth_instances"] < MIN_N:
                continue
            if r["fmax_precision"] is None or r["fmax_recall"] is None:
                continue
            rows.append({"name": TOOLS[tool]["name"], "label": setting_label(tool, nums["best_setting"]),
                         "kind": TOOLS[tool]["kind"], "group": group,
                         "stratum_label": "all proteins" if axis == "all" else stratum_words(axis, r["stratum"]),
                         "precision": r["fmax_precision"], "recall": r["fmax_recall"], "fmax": r["fmax"],
                         "n": r["n_truth_instances"]})
    return pl.DataFrame(rows)


def card_pr_figure(tool: str, nums: dict, res: pl.DataFrame) -> str:
    """Figure 14 of a card, or nothing when the card has no best setting."""
    if "best_setting" not in nums:
        return ""
    t = pr_points_table(tool, nums, res)
    if t.height == 0:
        return ""
    body, s = figures.draw_pr_points(t)
    where = ("Pfam truth set, raw calls, no relative" if nums["species"] == "all"
             else "Pfam truth set, raw calls, zebrafish as the relative")
    return fig_block(
        14, f"Precision and recall of {esc(TOOLS[tool]['name'])} ({esc(setting_label(tool, nums['best_setting']))}) at "
        "its Fmax cutoff, one point per subset of the proteins. The tables keep precision and recall at that one "
        "cutoff only, so the curve through the other cutoffs cannot be drawn.",
        f"{where}; subsets with at least {MIN_N} true domains. Up and to the right is better.", body, s, "fig-pr")


def fig_block(num: int, title: str, where: str, body: str, sentence: str, fid: str) -> str:
    return (f'<figure class="fgfig" id="{fid}"><figcaption><b>Figure {num}.</b> {title} '
            f'<span class="muted">{where}</span></figcaption>{body}'
            f'<p class="fg-sentence">{esc(sentence)}</p></figure>')


def leaderboard_figures(res: pl.DataFrame, upset: str = "") -> str:
    d, ds = figures.draw_distance(distance_table(res))
    i, is_ = figures.draw_identity(identity_table(res))
    f, fs = figures.draw_feature_types(feature_table(res))
    return (
        '<h2 id="figures">Where each tool stops</h2>'
        '<p class="prose oneline">These figures are drawn at fixed filters, named in each caption. The filters '
        'above change Table 1 only.</p>'
        + fig_block(11, "Fmax against how long ago human and the relative shared an ancestor, one line per tool and "
                    "setting, one dot per relative searched. The time axis is logarithmic: each tenfold step in "
                    "time takes the same width.",
                    "Pfam truth set, raw calls, all proteins. Divergence times are TimeTree 5's pairwise ages"
                    + (f"; {' and '.join(no_age_relatives(res))} is left out, as TimeTree gives no age for human "
                       "and a bacterium" if no_age_relatives(res) else "")
                    + ". Hover or tap a dot for its numbers.", d, ds,
                    "fig-distance")
        + fig_block(12, "Fmax by how close the nearest same-family domain in the relative is, in % identity.",
                    "Pfam truth set, raw calls, zebrafish as the relative. n = true domains in the bin, the same for "
                    "every tool. The last bin is drawn apart: it has no identity value.", i, is_, "fig-identity")
        + fig_block(13, "Fmax by Swiss-Prot feature type, one bar per tool (its best setting there). After each bar: "
                    "its Fmax, and n, the true features of that type.",
                    "Swiss-Prot truth set, raw calls, zebrafish as the relative; one shared Fmax scale. These are the "
                    "seven types asked for; the table's other Swiss-Prot types are in Table 1's filters.", f, fs,
                    "fig-features")
        + upset + NOT_DRAWN)


# --------------------------------------------------------------------------- figures 15-17
# Data steps for the figures read from the region pile-up tables (data/pileup/).

# A call finds a true region when it is correct (is_tp: the protein carries the family it
# names) and overlaps this region with an IoU of at least 0.5, the benchmark's rule
# (Methods, "From a search hit to a call"). is_tp alone is not enough here: on a protein
# with two copies of a family, a call correct for one copy sits in the other's window too.
IOU_FOUND = 0.5


def pileup_sets(calls: pl.DataFrame, regions: pl.DataFrame) -> tuple[list[dict], pl.DataFrame]:
    """The tools Figures 15-17 compare, in Table 1's order, and their calls, each with its
    IoU against its own region and whether it finds that region (column hit).

    hmmscan is left out: it scans Pfam's own models, which define these true regions, and
    searches no relative. kmerseek enters with one setting, KMER_PICK, the one its card and
    Figures 11-13 use (if the pile-up lacks it: the one that found the most regions here)."""
    calls = with_iou(calls, regions).with_columns((pl.col("is_tp") & (pl.col("iou") >= IOU_FOUND)).alias("hit"))
    found = (calls.filter(pl.col("hit")).group_by("tool", "setting")
             .agg(pl.col("row_id").n_unique().alias("n")))
    k = found.filter(pl.col("tool") == "kmerseek").sort(["n", "setting"], descending=[True, False])
    ks = KMER_PICK if KMER_PICK in k["setting"].to_list() else (k["setting"][0] if k.height else None)
    use = calls.filter((pl.col("tool") != "hmmscan") & ((pl.col("tool") != "kmerseek") | (pl.col("setting") == ks)))
    pairs = sorted(use.select("tool", "setting").unique().iter_rows(),
                   key=lambda ts: (list(KINDS).index(TOOLS[ts[0]]["kind"]), list(TOOLS).index(ts[0])))
    sets = [{"key": f"{t}|{s}", "tool": t, "setting": s, "name": TOOLS[t]["name"], "label": setting_label(t, s),
             "kind": TOOLS[t]["kind"]} for t, s in pairs]
    return sets, use.with_columns((pl.col("tool") + "|" + pl.col("setting")).alias("key"))


def upset_table(use: pl.DataFrame, regions: pl.DataFrame) -> pl.DataFrame:
    """Figure 15: one row per true region, with the tools that made a correct call on it."""
    f = use.filter(pl.col("hit")).group_by("row_id").agg(pl.col("key").unique().sort().alias("found_by"))
    return (regions.join(f, on="row_id", how="left")
            .with_columns(pl.col("found_by").fill_null(pl.lit([], dtype=pl.List(pl.String))),
                          pl.col("window_seq").str.slice(pl.col("true_start") - pl.col("window_offset"),
                                                         pl.col("true_end") - pl.col("true_start") + 1).alias("residues"))
            .select("row_id", "accession", "symbol", "pfam_id", "true_start", "true_end", "residues", "found_by"))


def with_iou(use: pl.DataFrame, regions: pl.DataFrame) -> pl.DataFrame:
    """Each call with its IoU against its own true region: shared residues over residues in either."""
    j = use.join(regions.select("row_id", "true_start", "true_end"), on="row_id", how="left")
    inter = (pl.min_horizontal("call_end", "true_end") - pl.max_horizontal("call_start", "true_start") + 1).clip(0)
    union = pl.max_horizontal("call_end", "true_end") - pl.min_horizontal("call_start", "true_start") + 1
    return j.with_columns((inter / union).alias("iou"))


def identity_bin(pident) -> str:
    """The identity bin of a region's closest same-family domain, from best_pident. Bins
    are [low, high) in %, the last one [60, 100]; no domain of the family is no_homolog."""
    if pident is None or (isinstance(pident, float) and math.isnan(pident)):
        return "no_homolog"
    for v, lo, hi in (("0-20%", 0, 20), ("20-30%", 20, 30), ("30-40%", 30, 40), ("40-60%", 40, 60)):
        if lo <= pident < hi:
            return v
    return "60-100%"


def gallery_table(sets: list[dict], use: pl.DataFrame, regions: pl.DataFrame) -> pl.DataFrame:
    """Figure 16: per identity bin, the region with the highest best-correct IoU, the one at
    the middle of the bin's found regions (the lower of the two middle ones for an even
    count; median_iou is the bin's true median), and a region no
    tool found (the one with calls from the most tools, then the lowest row). Ties go to the
    lowest row. One row per example and tool, with that tool's call of the highest IoU."""
    c = use
    best_tp = c.filter(pl.col("hit")).group_by("row_id").agg(pl.col("iou").max().alias("best_iou"))
    n_tools = c.group_by("row_id").agg(pl.col("key").n_unique().alias("n_calling"))
    r = (regions.join(best_tp, on="row_id", how="left").join(n_tools, on="row_id", how="left")
         .with_columns(pl.col("n_calling").fill_null(0),
                       pl.col("best_pident").map_elements(identity_bin, return_dtype=pl.String, skip_nulls=False)
                       .alias("stratum")))
    order = [v for v, _ in IDENTITY]
    words = {v: ("no same-family domain in the relative" if v == "no_homolog" else f"{w} identity") for v, w in IDENTITY}
    picks = []
    for i, st in enumerate(order):
        g = r.filter(pl.col("stratum") == st)
        if g.height == 0:
            continue
        found = g.filter(pl.col("best_iou").is_not_null()).sort(["best_iou", "row_id"], descending=[True, False])
        chosen = []
        if found.height:
            chosen.append(("best", found.row(0, named=True)))
            asc = found.sort(["best_iou", "row_id"])
            chosen.append(("median", asc.row((asc.height - 1) // 2, named=True)))
        missed = g.filter(pl.col("best_iou").is_null()).sort(["n_calling", "row_id"], descending=[True, False])
        if missed.height:
            chosen.append(("missed", missed.row(0, named=True)))
        for case, row in chosen:
            calls = c.filter(pl.col("row_id") == row["row_id"]).sort(["iou", "score", "call_start"], descending=[True, True, False])
            for s in sets:
                cc = calls.filter(pl.col("key") == s["key"])
                cr = cc.row(0, named=True) if cc.height else {}
                picks.append({
                    "stratum": st, "stratum_label": words[st], "stratum_order": i, "n_regions": g.height,
                    "n_found": found.height, "median_iou": found["best_iou"].median(), "case": case,
                    **{k: row[k] for k in ("row_id", "symbol", "accession", "pfam_id", "true_start", "true_end",
                                           "window_seq", "window_offset", "best_iou")},
                    "set_name": pileup_figures.set_name(s), "kind": s["kind"],
                    "call_start": cr.get("call_start"), "call_end": cr.get("call_end"), "iou": cr.get("iou"),
                    "is_tp": cr.get("hit"), "score": cr.get("score")})
    return pl.DataFrame(picks, infer_schema_length=None)


def proteome_table(sets: list[dict], use: pl.DataFrame, regions: pl.DataFrame) -> pl.DataFrame:
    """Figure 17: one row per protein of the pile-up set; for each kind of tool, whether a
    tool of that kind made a correct call on one of its regions; and the hover text."""
    kind_of = {s["key"]: s["kind"] for s in sets}
    per = (use.filter(pl.col("hit")).join(regions.select("row_id", "accession"), on="row_id")
           .group_by("accession", "key").agg(pl.col("row_id").n_unique().alias("n")))
    prot = regions.group_by("accession").agg(pl.col("symbol").first(), pl.len().alias("n_regions")).sort("accession")
    rows = []
    found = {}
    for r in per.iter_rows(named=True):
        found.setdefault(r["accession"], {})[r["key"]] = r["n"]
    for r in prot.iter_rows(named=True):
        f = found.get(r["accession"], {})
        detail = (f'{r["symbol"] or r["accession"]} (UniProt {r["accession"]}), {r["n_regions"]} true Pfam '
                  f'region{"s" if r["n_regions"] != 1 else ""}. Regions found: '
                  + ", ".join(f'{pileup_figures.set_name(s)} {f.get(s["key"], 0)}' for s in sets) + ".")
        rows.append({"accession": r["accession"], "symbol": r["symbol"], "n_regions": r["n_regions"],
                     **{k: any(kind_of[key] == k for key in f) for k in ("letters", "profiles", "shapes", "kmers")},
                     "detail": detail})
    return pl.DataFrame(rows)


def pileup_figures_html(data: Path) -> dict:
    """Figures 15-17 and data/upset.json from the pile-up tables."""
    calls = pl.read_parquet(data / "pileup/calls.parquet")
    regions = pl.read_parquet(data / "pileup/regions.parquet")
    sets, use = pileup_sets(calls, regions)
    up = upset_table(use, regions)
    u, us = pileup_figures.draw_upset(up, sets)
    g, gs = pileup_figures.draw_gallery(gallery_table(sets, use, regions))
    m, ms = pileup_figures.draw_proteome_map(proteome_table(sets, use, regions), {k: v["label"] for k, v in KINDS.items()})
    ks = next(s for s in sets if s["tool"] == "kmerseek")
    where = (f"The {regions.height:,} true Pfam regions on {regions['accession'].n_unique():,} human proteins of the "
             "region pile-up page, zebrafish as the relative, raw calls. A region counts as found by a tool when the "
             f"tool made a correct call that overlaps it with an IoU of at least {IOU_FOUND}. kmerseek is shown at one setting ({esc(ks['label'])}), the "
             "one on its tool card. hmmscan is left out: Pfam's regions are defined by its models.")
    return {
        "upset": fig_block(15, "Which tools found which true regions, as an UpSet plot: each column is one combination "
                           "of tools, and its bar counts the regions found by those tools and no other.", where, u, us,
                           "fig-upset"),
        "upset_json": pileup_figures.upset_lists(up),
        "gallery": fig_block(16, "Three real regions per identity bin, with each tool's best call drawn under the protein. "
                             "Identity is that of the closest same-family domain in zebrafish. The tables do not hold the "
                             "aligned residues of each call, so the residues of the true region are shown instead.",
                             where, g, gs, "fig-gallery"),
        "map": fig_block(17, "Every protein of the pile-up set as a tile, coloured by which kinds of tool found one of "
                         "its true regions. Tiles with more kinds come first.", where, m, ms, "fig-map"),
    }


def page_proteins(src: dict, fig: str) -> str:
    body = f"""<h1>Protein map</h1>
<p class="lede">Which proteins each kind of tool labels, one tile per protein.</p>
<p class="prose">This page stands in for the organism page, which is being built separately; the
same draw function (<span class="mono">draw_proteome_map</span> in
<span class="mono">scripts/pileup_figures.py</span>) takes one row per protein of any organism. Here it
shows the human proteins of the <a href="pileup.html">region pile-up</a>, searched against zebrafish:
these are the only proteins the copied tables hold call by call.</p>
{fig}
"""
    return layout("Protein map", "proteins", body, src, head='<script defer src="assets/figures.js"></script>',
                  description="One tile per human protein, coloured by which kinds of tool found its Pfam regions.")


# Figures asked for that the copied tables cannot support. Each names what is missing, so
# nothing is drawn from a guess.
NOT_DRAWN = """<details class="prose" id="not-drawn"><summary>Figures not drawn, and what the tables lack</summary>
<ul>
<li><b>Calibration</b> (a tool's own E-value or score against the share of its calls that are correct):
the per-call table behind the region pile-up page keeps one score per call and no E-value. It also keeps
only calls that name the true region's own family. Calls naming another family are not in it, so the
share of calls that are correct cannot be counted.</li>
<li><b>Wrong calls above the tool's recommended cutoff, per 1,000 proteins</b>: needs the same wrong-family
calls, and each tool's recommended cutoff in the unit its documentation uses (an E-value).</li>
<li><b>Precision when two tools agree</b>: needs the wrong-family calls too, for both tools.</li>
<li><b>Precision-recall curves</b>: <span class="mono">results.parquet</span> keeps precision and recall at
the Fmax cutoff only. The curve needs them at every cutoff tried. Each tool card shows the one point
(Figure 14).</li>
<li><b>Signal peptides and disordered regions</b> in Figure 13: the Swiss-Prot feature types in the table
do not include them.</li>
</ul></details>"""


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
    bs = nums.get("best_setting")
    where = f"{base_words}, setting {setting_label(tool, bs) if bs else 'none'}"
    a1 = answer(nums.get("identity", {}), ["40-60%", "60-100%"], ["0-20%", "20-30%", "30-40%"],
                STRATUM_WORDS["identity"])
    if a1:
        q.append("1. **Is the closest same-family domain in the relative you will search at least "
                 f"40% identical, for most of your proteins?** {a1} ({where}; subsets with at least "
                 f"{MIN_N} true instances.)")
    elif nums.get("identity"):
        q.append("1. **Is the closest same-family domain in the relative you will search at least "
                 f"40% identical?** Too few true instances (under {MIN_N}) in the identity subsets to say.")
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
            q.append(f"3. **Can you spend about {ch['cpu_h_per_1000_queries']:.3g} core-hours per "
                     "1,000 proteins?** That is the measured cost of scanning them against Pfam's "
                     "models.")
        else:
            q.append(f"3. **Can you spend about {ch['cpu_h_per_1000_queries']:.3g} core-hours{extra} "
                     "per 1,000 proteins for each relative you search?** That is the measured mean "
                     "per relative; see \"Cost per 1,000 queries\" below.")
    else:
        q.append("3. **Can you afford the search?** Its cost was not measured in this run.")
    return q


def page_card(tool: str, md: tuple[str, str], src: dict, fig: str, cl: dict | None = None,
              fm_rows: list[dict] | None = None) -> str:
    ext = ["fenced_code", "attr_list", "tables"]
    # The HTML card draws the failure modes as their own section, so drop them from the Markdown part.
    top_md = re.sub(r"## Known failure modes\n.*?(?=\n## )", "", md[0], flags=re.S)
    top, rest = (markdown.markdown(x, extensions=ext) for x in (top_md, md[1]))
    crumb = f'<nav class="crumb" aria-label="Breadcrumb"><a href="index.html">Tool cards</a> › {esc(TOOLS[tool]["name"])}</nav>'
    body = (f'{crumb}<div class="card">{top}{fig}</div>\n'
            + (claims_card(cl, up="../") if cl else "")
            + fm_section(tool, fm_rows or [], up="../")
            + f'<div class="card card-rest">{rest}</div>\n<p><a href="index.html">All tool cards</a> · '
            f'<a href="{tool}.md">this card as Markdown</a> · <a href="{tool}.json">as JSON</a></p>')
    return layout(f"{TOOLS[tool]['name']} card", "tools", body, src, depth=1,
                  head='<script defer src="../assets/figures.js"></script>',
                  description=f"What {TOOLS[tool]['name']} compares, what it needs, where it is strong and weak, and what it costs.")


# Licence categories a tool card can be filtered by; each tool's is set in scripts/tools.py.
LICENCE_TAGS = ("permissive licence", "GPL-3.0")
SHORT_KIND = {"letters": "aligns letters", "profiles": "family profiles", "shapes": "3-D shape letters",
              "kmers": "reduced-alphabet k-mers", "models": "Pfam models", "nosearch": "no search (baseline)"}


def tool_filters(t: str) -> dict:
    """The three things a reader filters tool cards by, from the tool facts."""
    info = TOOLS[t]
    if info["licence_tag"] not in LICENCE_TAGS:
        raise SystemExit(f"{t}: licence_tag {info['licence_tag']!r} is not one of {LICENCE_TAGS}")
    return {"structure": "needed" if info["needs"]["3D structure prediction"] else "not needed",
            "gpu": "needed" if info["needs"]["GPU"] else "not needed",
            "licence": info["licence_tag"]}


def best_by_relative(res: pl.DataFrame) -> dict:
    """tool -> {relative: best Fmax over its settings}, Pfam domains, raw calls, all proteins."""
    q = res.filter((pl.col("truth_set") == "pfam") & (pl.col("calls") == "raw") & (pl.col("stratum_axis") == "all"))
    out: dict = {}
    for r in q.group_by("tool", "species").agg(pl.col("fmax").max()).iter_rows(named=True):
        out.setdefault(r["tool"], {})[r["species"]] = r["fmax"]
    return out


def fmax_strip(t: str, best: dict, rel_order: list[str], ymax: float) -> str:
    """One bar per relative, nearest to farthest, height = the tool's best Fmax there on the
    0-to-ymax scale every card shares; a grey x where it was not run."""
    mine = best.get(t, {})
    if set(mine) <= {"all"}:
        return ('<p class="strip-none">Searches Pfam\'s models, not a relative, so it has one number '
                'and no bar per relative.</p>')
    W, H, L, B = 300, 64, 30, 30
    bw = (W - L) / len(rel_order)
    sy = lambda v: 4 + (1 - v / ymax) * (H - B - 4)  # noqa: E731
    parts = [f'<line x1="{L}" x2="{W}" y1="{sy(0):.1f}" y2="{sy(0):.1f}" class="st-base"/>',
             f'<line x1="{L}" x2="{W}" y1="{sy(ymax):.1f}" y2="{sy(ymax):.1f}" class="st-grid"/>',
             f'<text x="{L - 4}" y="{sy(ymax) + 4:.1f}" text-anchor="end" class="st-t">{ymax:.2f}</text>',
             f'<text x="{L - 4}" y="{sy(0) + 4:.1f}" text-anchor="end" class="st-t">0</text>']
    labels = []
    for k, sp in enumerate(rel_order):
        x = L + k * bw
        v = mine.get(sp)
        if v is None:
            cx, cy = x + bw / 2, sy(0) - 6
            parts.append(f'<path d="M{cx - 3.5:.1f},{cy - 3.5:.1f} l7,7 M{cx + 3.5:.1f},{cy - 3.5:.1f} l-7,7" class="st-nr"/>')
            labels.append(f"{SPECIES[sp]} ({rel_age(sp)}): not run")
        else:
            parts.append(f'<rect x="{x + 1.5:.1f}" y="{sy(v):.1f}" width="{bw - 3:.1f}" height="{sy(0) - sy(v):.1f}" '
                         f'fill="var(--k-{TOOLS[t]["kind"]})"><title>{esc(SPECIES[sp])}, {rel_age(sp)}: Fmax {v:.3f}</title></rect>')
            labels.append(f"{SPECIES[sp]} ({rel_age(sp)}): {v:.3f}")
    f, l = rel_order[0], rel_order[-1]
    parts.append(f'<text x="{L}" y="{H - 12}" class="st-l">{esc(SPECIES[f])}, {rel_age(f)}</text>')
    parts.append(f'<text x="{W}" y="{H - 12}" text-anchor="end" class="st-l">{esc(SPECIES[l])}, {rel_age(l)}</text>')
    return (f'<svg class="strip" viewBox="0 0 {W} {H}" role="img" aria-label="best Fmax at each relative: {esc("; ".join(labels))}">'
            f'{"".join(parts)}</svg>')


FILTER_GROUPS = [("structure", "3D structure prediction"), ("gpu", "GPU"), ("licence", "Licence")]


def page_tools_index(src: dict, tools_used: set[str], res: pl.DataFrame, comp: pl.DataFrame,
                     claims_by_tool: dict, fm: dict) -> str:
    rel_order = (res.filter(pl.col("species") != "all").select("species", "species_mya").unique()
                 .sort("species_mya", "species", nulls_last=True)["species"].to_list())
    best = best_by_relative(res)
    ymax = math.ceil(max(v for t in best.values() for sp, v in t.items() if sp != "all") * 20) / 20
    entries = []
    for t in tools_used:
        nums = card_numbers(t, res, comp)
        b = nums.get("best_all")
        ch = nums.get("cost_here")
        cost = (ch["cpu_h_per_1000_queries"] * R_CPU + ch["gpu_h_per_1000_queries"] * R_GPU) if ch else None
        entries.append((t, nums, b["fmax"] if b else None, cost))
    # Best Fmax first; hmmscan, which searches no relative, last.
    entries.sort(key=lambda e: (e[0] == "hmmscan", -(e[2] or 0), e[0]))
    cards = []
    for t, nums, fmax, cost in entries:
        info = TOOLS[t]
        f = tool_filters(t)
        cl = claims_by_tool.get(t)
        n_fm = sum(t in r["shown_on_cards"] for r in fm["entries"])
        tags = [f'<span class="tc-tag">needs 3D structure prediction</span>' if f["structure"] == "needed" else "",
                f'<span class="tc-tag">needs GPU</span>' if f["gpu"] == "needed" else "",
                f'<span class="tc-tag">{esc(f["licence"])}</span>',
                '<span class="tag warn">graded on its own models under Pfam</span>' if t == "hmmscan" else "",
                f'<span class="tc-tag">claims: {cl["counts"]["alive"]} hold{"s" if cl["counts"]["alive"] == 1 else ""}, {cl["counts"]["retired"]} disproved</span>' if cl else "",
                f'<a class="tc-tag" href="{t}.html#failure-modes">known failure modes: {n_fm or "none recorded yet"}</a>']
        where = "no relative" if nums["species"] == "all" else "zebrafish"
        nums_html = (f'<div class="tc-nums"><span><b>{fmax:.3f}</b> best Fmax</span>'
                     f'<span><b>{"$" + format(cost, ".3g") if cost is not None else "not measured"}</b> per 1,000 queries</span>'
                     f'<span class="muted">Pfam, raw calls, {where}; {esc(setting_label(t, nums["best_setting"]))}</span></div>'
                     if fmax is not None else '<div class="tc-nums"><span><span class="nr">×</span> not run</span></div>')
        first = info["compares"].split(". ")[0].rstrip(".") + "."
        data = " ".join(f'data-{k}="{esc(v)}"' for k, v in f.items())
        cards.append(f"""<li class="tc" {data}>
<h2 class="tc-name"><span class="kind k-{info['kind']}" aria-hidden="true"></span><a href="{t}.html">{esc(info["name"])}</a></h2>
{nums_html}
<p class="tc-desc">{esc(first)}</p>
{fmax_strip(t, best, rel_order, ymax)}
<div class="tc-tags">{"".join(x for x in tags if x)}</div></li>""")
    rows = []
    for key, label in FILTER_GROUPS:
        vals = sorted({tool_filters(t)[key] for t in tools_used})
        chips = '<button type="button" class="chip" data-f="" aria-pressed="true">any</button>' + "".join(
            f'<button type="button" class="chip" data-f="{esc(v)}" aria-pressed="false">{esc(v)}</button>' for v in vals)
        rows.append(f'<div class="tc-frow" role="group" aria-label="{esc(label)}" data-key="{key}">'
                    f'<span class="tc-flab">{esc(label)}</span>{chips}</div>')
    x_mark = '<svg width="12" height="12" aria-hidden="true"><path d="M2.5,2.5 l7,7 M9.5,2.5 l-7,7" class="st-nr"/></svg>'
    body = f"""<h1>Tool cards</h1>
<p class="lede">One card per tool, best Fmax first: what it compares, whether it will work for your
proteins, where it is strong and weak, what it costs, and the exact command that was run.</p>
<details class="choices tc-filters"><summary><span class="choices-label">Filter the cards</span>
<span class="choices-now" id="tc-count"></span></summary>
<div class="tc-fbox">{"".join(rows)}</div></details>
<figure class="tcfig">
<figcaption><b>Figure 1.</b> Each tool's best Fmax at each of the {len(rel_order)} relatives, one bar per
relative {esc(rel_order_words(rel_order))}: Pfam domains, raw calls, all proteins, best
over the tool's settings. Every card uses the same scale, 0 to {ymax:.2f}. Hover a bar for its relative and number.</figcaption>
{legend_kinds(tools_used)}
<div class="legend"><span class="item">{x_mark} not run at that relative</span></div>
<ul class="tc-grid" id="tc-grid">{"".join(cards)}</ul>
</figure>
<script>
(function () {{
  const cards = [...document.querySelectorAll(".tc")], count = document.getElementById("tc-count");
  const want = {{}};
  function apply() {{
    let n = 0;
    for (const c of cards) {{
      const ok = Object.entries(want).every(([k, v]) => !v || c.dataset[k] === v);
      c.hidden = !ok; n += ok;
    }}
    count.textContent = "showing " + n + " of " + cards.length + " tools";
  }}
  document.querySelectorAll(".tc-frow").forEach((row) => row.querySelectorAll(".chip").forEach((b) => b.addEventListener("click", () => {{
    want[row.dataset.key] = b.dataset.f;
    row.querySelectorAll(".chip").forEach((x) => x.setAttribute("aria-pressed", x === b));
    apply();
  }})));
  apply();
}})();
</script>"""
    return layout("Tool cards", "tools", body, src, depth=1,
                  description="One card per protein annotation tool, best Fmax first, with its cost and a bar per relative searched.")


def parse_tables(md: str) -> list[tuple[list[str], list[list[str]]]]:
    """Every markdown table in coverage.md as (header, rows)."""
    out, cur = [], None
    for ln in md.splitlines():
        if ln.startswith("|"):
            cells = [c.strip() for c in ln.strip().strip("|").split("|")]
            if cur is None:
                cur = (cells, [])
            elif not set("".join(cells)) <= set("-: "):
                cur[1].append(cells)
        elif cur is not None:
            out.append(cur)
            cur = None
    if cur is not None:
        out.append(cur)
    return out


def parse_coverage(md: str):
    """First table: tool by stratum axis. Returns (axes, rows) where rows are [tool, *counts]."""
    head, rows = parse_tables(md)[0]
    return head[1:], rows


AXIS_TITLES = {"target species": "whole set, per relative", "identity": "% identity to nearest relative",
               "plddt": "AlphaFold pLDDT", "feature_type": "Swiss-Prot feature type",
               "feature_length_bin": "region length"}
# One-line titles for the experiment ids in coverage.md, from data/inventory.md (the id is the
# hover text and stays in the page's JSON).
EXPERIMENT_TITLES = {
    "alphabet_ranking_three_cases": "Alphabets ranked on three test proteins (notebook 241)",
    "dark_set_accuracy": "Invertebrate dark set: accuracy of the best kmerseek setting",
    "dark_set_gain": "Invertebrate dark set: what kmerseek reaches",
    "dark_set_pfam_fmax": "Invertebrate dark set: Fmax against Pfam (notebook 291)",
    "deep_twilight": "Deep-twilight controls, 16 proteins (notebook 252)",
    "elm_cover": "Short linear motifs (ELM) covered (notebook 253)",
    "qfo_region_midi": "Domain finding, 9 relatives",
    "qfo_region_midi_plus": "Domain finding, 15 relatives (this leaderboard)",
    "qfo_region_mini": "Domain finding, test set of 2 relatives",
    "scope40_v040": "SCOPe40 structural classes, kmerseek 0.4 (notebook 277)",
    "scope40_v040_below_kmin": "SCOPe40, kmerseek 0.4, k below the usual minimum",
    "scope40_v040_shuffled_k2_seed1": "SCOPe40 control: alphabet letters shuffled",
}
# Rows of coverage.md with no tool card: a plain name instead of the id.
NO_CARD_NAMES = {"mmseqs2": "MMseqs2, search mode not recorded", "folddisco": "Folddisco", "reseek": "Reseek"}
NULL_CONTROL = "scope40_v040_shuffled_k2_seed1"


def does_not_apply(tool: str, col: str) -> bool:
    """A square no run could fill: hmmscan searches no relative, so it has no identity to a
    relative; the shuffled-alphabet SCOPe run is a control for kmerseek only."""
    return (tool == "hmmscan" and col == "identity") or (col == NULL_CONTROL and tool != "kmerseek")


def page_coverage(cov_md: str, src: dict, species_mya: dict) -> str:
    tables = parse_tables(cov_md)
    kinds = list(KINDS)

    def name(t):
        return TOOLS[t]["name"] if t in TOOLS else NO_CARD_NAMES.get(t, t)

    def tool_cell(t):
        if t in TOOLS:
            return (f'<span class="kind k-{TOOLS[t]["kind"]}" aria-hidden="true"></span>'
                    f'<a href="tools/{t}.html">{esc(TOOLS[t]["name"])}</a>')
        return f'<span title="{esc(t)}">{esc(name(t))}</span> <span class="muted">(no card)</span>'

    def order(t):
        return (kinds.index(TOOLS[t]["kind"]), list(TOOLS).index(t)) if t in TOOLS else (len(kinds), name(t))

    figs, todo, n_on, n_off, n_na = [], {}, 0, 0, 0
    for k, (head, rows) in enumerate(tables[:2]):
        cols = head[1:]
        labels = [(AXIS_TITLES.get(c, c) if k == 0 else EXPERIMENT_TITLES.get(c, c), c) for c in cols]
        th = "".join(f'<th scope="col" title="{esc(c)}">{esc(x)}</th>' for x, c in labels)
        body = []
        for r in sorted(rows, key=lambda r: order(r[0])):
            tds = []
            for c, v in zip(cols, r[1:]):
                on = v != ""
                na = not on and does_not_apply(r[0], c)
                n_on += on
                n_na += na
                n_off += not on and not na
                if not on and not na and k == 1:
                    todo.setdefault(c, []).append(r[0])
                if on:
                    mark = f'<span class="sq on" role="img" aria-label="measured"></span><br><span class="mono">{esc(v)}</span>'
                elif na:
                    mark = '<span class="na" role="img" aria-label="does not apply">–</span>'
                else:
                    mark = '<span class="nr" role="img" aria-label="not run">×</span>'
                tds.append(f'<td data-measured="{"1" if on else "na" if na else "0"}">{mark}</td>')
            body.append(f'<tr><td class="txt">{tool_cell(r[0])}</td>{"".join(tds)}</tr>')
        title = ("Table 2a. Tool by subset of the proteins" if k == 0 else "Table 2b. Tool by experiment")
        summed = ("experiments, query sets, relatives and truth sets" if k == 0
                  else "the query sets, relatives, truth sets and subsets of that experiment")
        figs.append(f"""<figure>
<figcaption><b>{title}.</b> The number under each filled square is the count of true instances scored,
summed over {summed}. Hover a column name for its id in the tables.</figcaption>
<div class="tablebox"><table class="cov{" cov-exp" if k == 1 else ""}"><thead><tr><th class="txt" scope="col">Tool</th>{th}</tr></thead>
<tbody>{"".join(body)}</tbody></table></div>
</figure>""")
    todo_html = "".join(
        f'<li><b title="{esc(c)}">{esc(EXPERIMENT_TITLES.get(c, c))}</b>: {esc(", ".join(name(t) for t in sorted(ts, key=order)))}</li>'
        for c, ts in todo.items())
    body = f"""<h1>Coverage</h1>
<p class="lede">What has been measured, across every experiment in the tables, and what has not.
Every × is a run still to do.</p>
<div class="legend" aria-label="Key to Tables 2a and 2b">
<span class="item"><span class="sq on"></span> measured, with the number of true instances scored</span>
<span class="item"><span class="nr">×</span> not run</span>
<span class="item"><span class="na">–</span> does not apply: hmmscan searches no relative, and the shuffled-alphabet run is a control for kmerseek only</span>
</div>
{legend_kinds(set(TOOLS))}
{"".join(figs)}
<p class="prose muted">{n_on} squares are filled, {n_off} are not run and {n_na} do not apply. Where each
experiment's output came from, and which outputs were left out and why:
<a href="data/inventory.md">inventory.md</a> (copied with the tables).</p>
<h2>What to run next</h2>
<p class="prose">One line per experiment: the tools it has not run yet.</p>
<ul class="prose todo">{todo_html}</ul>"""
    return layout("Coverage", "coverage", body, src,
                  description="Which tool, subset and experiment combinations have been measured and which have not been run.")


def no_search_section(base: pl.DataFrame | None) -> str:
    """Methods: the no-search baselines, from data/no_search_baselines.parquet."""
    if base is None:
        return ('<h2 id="no-search">No-search baselines</h2>\n<p>Not in this build: '
                f'<span class="mono">data/{NO_SEARCH}</span> was not copied.</p>')
    one = base.filter((pl.col("calls") == "raw") & (pl.col("species") == base["species"].min()))
    items = []
    for t, b in BASELINES.items():
        rows = one.filter((pl.col("tool") == t) & pl.col("applicable"))
        if rows.height == 0:
            items.append(f"<li><b>{esc(b['name'])}</b>: {esc(b['what'])} Can address: {esc(b['addresses'])}. "
                         "Not in this build's table yet.</li>")
            continue
        cells = rows.filter(pl.col("stratum_axis").is_in(["all", "feature_type"])).sort("truth_set", "stratum")
        shown = "; ".join(f"{TRUTH[r['truth_set']]}, {('all proteins' if r['stratum'] == 'all' else r['stratum'])}: "
                          f"Fmax {r['fmax']:.3f} (n = {r['n_truth_instances']:,}"
                          + (f", fewer than {MIN_N}: too few to read)" if r["n_truth_instances"] < MIN_N else ")")
                          for r in cells.iter_rows(named=True))
        items.append(f"<li><b>{esc(b['name'])}</b>: {esc(b['what'])} Can address: {esc(b['addresses'])}. "
                     f"{esc(shown)}.</li>")
    src_paths = sorted(set(pl.read_parquet(Path(DATA_DIR) / NO_SEARCH)["source_path"].to_list()))
    return f"""<h2 id="no-search">No-search baselines</h2>
<p>A baseline row reads only the query sequence: it searches no relative and copies nothing.
It answers what score a reader gets with no database at all. Gillis and Pavlidis (2013) asked
every function benchmark for such a row, after a method that gave every protein the same
annotation scored well in the first CAFA. Each baseline is scored by the same code and
against the same truth tables as the search tools.</p>
<ul>{"".join(items)}</ul>
<p>Each baseline can address only some cells: a hydropathy scan can call a membrane-spanning
segment but not a Pfam family. Every other cell shows <i>not applicable</i>, never 0. In Table 1
the baselines sit under the search tools, whatever the sort.</p>
<p><b>Reading a tool below a baseline.</b> Where a search tool's Fmax is below a baseline's on
the same truth set and subset, the search has found nothing there that the query sequence
alone does not give. On Swiss-Prot TRANSMEM, for example, a tool below the Kyte-Doolittle scan
calls membrane-spanning segments less well than a hydropathy average does, so its score there
says nothing about whether it found related proteins. On Pfam, a tool below the Pfam family
frequency row does no better than giving every protein the most common family of its length.</p>
<p>A baseline row is the same under every relative and under raw and dedup, since it searches
no relative and makes no copies to merge. Its cost is the run time of its own tasks per 1,000
queries, from the run's task records; where the table holds none, the cost reads
<i>not measured</i>. Source of these rows: {"; ".join(f"<span class=\"mono wrapany\">{esc(x)}</span>" for x in src_paths)}.</p>"""


def query_strata_counts(data: Path) -> dict | None:
    """Queries per bin of each protein-level query-side axis, from query_strata.tsv, and per
    relative for nearest-protein identity, from query_nearest_hits.tsv. None when the copied
    commit has no query-strata tables."""
    qs = data / "query_strata"
    if not (qs / "query_strata.tsv").exists():
        return None
    q = pl.read_csv(qs / "query_strata.tsv", separator="\t")
    hits = pl.read_csv(qs / "query_nearest_hits.tsv", separator="\t")
    words = {axis: dict(bins) for axis, _, _, bins in QUERY_STRATA}
    labels = {axis: label for axis, label, _, _ in QUERY_STRATA}
    axes = []
    for axis in ["membrane", "low_complexity", "protein_length", "busco"]:
        n = dict(q.group_by(axis).len().iter_rows())
        axes.append({"axis": axis, "label": labels[axis],
                     "bins": [(v, words[axis][v], n.get(v, 0)) for v in words[axis]]})
    ident_bins = list(words["nearest_identity"])
    by_sp: dict = {}
    for sp, b, n in hits.group_by("species", "nearest_identity").len().iter_rows():
        by_sp.setdefault(sp, {})[b] = n
    busco = json.loads((qs / "busco_summary.json").read_text())
    src = json.loads((data / "SOURCE.json").read_text())
    return {"commit": src.get("query_strata_commit") or src["commit"], "repo": src["repo"],
            "n_queries": q.height, "axes": axes, "ident_bins": ident_bins,
            "ident": {sp: [by_sp[sp].get(b, 0) for b in ident_bins] for sp in sorted(by_sp)},
            "busco": busco, "commands": (qs / "commands.sh").read_text()}


def query_strata_section(qc: dict | None, res: pl.DataFrame) -> str:
    """Methods: the query-side subsets, how many queries fall in each bin, and the commands."""
    if qc is None:
        return ""
    scored = res.filter(pl.col("stratum_axis").is_in([a for a, _, _, _ in QUERY_STRATA])).height
    status = ("The leaderboard's chip rows for these subsets read the rescored run."
              if scored else
              "The run behind the leaderboard has not yet been scored on these subsets, so their "
              "chips say \u201cnot run\u201d. The counts below are of the queries alone.")
    words = {axis: dict(bins) for axis, _, _, bins in QUERY_STRATA}
    rows = "".join(
        f'<tr data-axis="{esc(a["axis"])}" data-bin="{esc(v)}"><td>{esc(a["label"])}</td>'
        f'<td>{esc(w)}</td><td class="num">{n:,}</td></tr>'
        for a in qc["axes"] for v, w, n in a["bins"])
    head = "".join(f"<th>{esc(words['nearest_identity'][b])}</th>" for b in qc["ident_bins"])
    irows = "".join(
        f'<tr data-species="{esc(sp)}"><td>{esc(SPECIES.get(sp, sp))}</td>'
        + "".join(f'<td class="num" data-bin="{esc(b)}">{n:,}</td>'
                  for b, n in zip(qc["ident_bins"], ns))
        + "</tr>" for sp, ns in qc["ident"].items())
    br = qc["busco"]["results"]
    pct = {k: br.get(k) for k in ("Complete percentage", "Fragmented percentage",
                                  "Missing percentage")}
    busco_line = (f"BUSCO on the whole human proteome ({esc(qc['busco']['lineage'])}): complete "
                  f"{pct['Complete percentage']}%, fragmented {pct['Fragmented percentage']}%, "
                  f"missing {pct['Missing percentage']}% of {br.get('n_markers')} genes."
                  if None not in pct.values() else "")
    return f"""
<h2 id="your-proteome">Subsets you can compute for your own proteome</h2>
<p>Eight more ways to cut the proteins need no known annotation, so you can compute them for your
own proteins and read off the rows that match. {status} The subset tables come from
<a class="mono" href="https://github.com/{qc['repo']}/commit/{qc['commit']}">{qc['commit'][:8]}</a>
(<span class="mono">results/leaderboard/query_strata</span>).</p>
<ul>
<li><b>Nearest protein in the relative, % identity</b>: the whole protein's identity to its best
MMseqs2 hit in the relative's proteome. Identity to Swiss-Prot would say nothing here, because every
one of the {qc['n_queries']:,} human queries is itself in Swiss-Prot. So the reference is the
proteome you copy annotations from. This differs from the identity subset above, which is per
domain and per family.</li>
<li><b>Membrane class</b> (DeepTMHMM), <b>low-complexity share</b> (SEG), <b>protein length</b> and
<b>BUSCO gene model</b>: one value per protein.</li>
<li><b>Region length</b>, and how widely the region's Pfam family occurs: in how many of the
<b>three domains of life</b> (archaea, bacteria, eukaryotes) and in how many <b>phyla</b>. One value
per annotated region; the family spread exists for the Pfam truth sets only.</li>
</ul>
<div class="box" id="qs-box"><b>Compute these for your proteome</b>
<pre id="qs-commands">{esc(qc['commands'])}</pre></div>
<table class="qs" id="qs-counts"><caption>Queries in each bin, of {qc['n_queries']:,}</caption>
<thead><tr><th>subset</th><th>bin</th><th>queries</th></tr></thead><tbody>{rows}</tbody></table>
<table class="qs" id="qs-ident"><caption>Queries by identity to their nearest protein in each relative</caption>
<thead><tr><th>relative</th>{head}</tr></thead><tbody>{irows}</tbody></table>
<p id="qs-busco">{busco_line}</p>
"""


def page_methods(res: pl.DataFrame, comp: pl.DataFrame, src: dict, prov: dict, gallery: str = "",
                 base: pl.DataFrame | None = None) -> str:
    ex = best_by(res, tool="hmmer3_phmmer", setting="default", truth_set="pfam", calls="raw",
                 species="zebrafish", stratum_axis="all", stratum="all").row(0, named=True)
    P, R = ex["fmax_precision"], ex["fmax_recall"]
    f_check = 2 * P * R / (P + R)
    assert abs(f_check - ex["fmax"]) < 1e-9, (f_check, ex["fmax"])
    cx = comp.filter((pl.col("tool") == "hmmer3_phmmer") & (pl.col("species") == "zebrafish")).row(0, named=True)
    cpu_h = cx["cores"] * cx["wall_s"] / 3600
    assert abs(cpu_h - cx["cpu_h_total"]) < 1e-9, (cpu_h, cx["cpu_h_total"])
    per1k = cpu_h / cx["n_relatives"] * 1000 / cx["n_queries"]
    cost = per1k * R_CPU
    ded = best_by(res, tool="hmmer3_phmmer", setting="default", truth_set="pfam", calls="dedup",
                  species="zebrafish", stratum_axis="all", stratum="all").row(0, named=True)
    n_group_rows = res.filter(pl.col("stratum_axis") == "gene_group").height
    n_rows = res.height - n_group_rows
    pr5 = comp.filter(pl.col("tool") == "prostt5").row(0, named=True)
    long = pl.read_parquet(Path(DATA_DIR) / "results.parquet")
    n_long = long.height
    n_exp_long = long.filter(pl.col("experiment") == EXPERIMENT).height
    exps = sorted(long["experiment"].unique().to_list())
    pfn_all = best_by(res, tool="hmmer3_phmmer", truth_set="pfamn", calls="raw", species="zebrafish",
                      stratum_axis="all").row(0, named=True)["n_truth_instances"]
    pfn_nh = best_by(res, tool="hmmer3_phmmer", truth_set="pfamn", calls="raw", species="zebrafish",
                     stratum_axis="identity", stratum="no_homolog").row(0, named=True)["n_truth_instances"]
    pfn = {"all": pfn_all, "nohom": pfn_nh}
    n_rel = res.filter(pl.col("species") != "all")["species"].n_unique()

    body = rf"""<h1>Methods</h1>
<p class="lede">How each score and cost on this site is computed, which proteins were searched, and
how the truth sets were built.</p>
<nav class="toc" aria-label="Contents"><b>Contents</b>
<ol><li><a href="#data">The benchmark run</a></li><li><a href="#no-winner">No tool wins everywhere</a></li>
<li><a href="#calls">From a search hit to a call</a></li>
<li><a href="#scores">The scores</a>: <a href="#fmax">Fmax</a>, <a href="#auprc">AUPRC</a>, <a href="#iou">median IoU</a>,
<a href="#n">true instances</a>, <a href="#cpu">core-hours</a>, <a href="#cost">estimated cost</a></li>
<li><a href="#truth">Truth sets</a></li><li><a href="#dedup">Dedup against raw</a></li>
<li><a href="#subsets">Subsets of the proteins</a></li><li><a href="#no-search">No-search baselines</a></li>
<li><a href="#scope40">SCOPe40: ranking a domain's relatives</a> (not scored yet)</li>
<li><a href="#your-proteome">Subsets you can compute for your own proteome</a></li>
<li><a href="#checks">Checks on this site</a></li>
<li><a href="#experiments">Experiments in the tables</a></li></ol></nav>
<div class="prose">
<h2 id="data">The benchmark run</h2>
<p>The historical leaderboard uses experiment
<span class="mono">{EXPERIMENT}</span>. It searched {prov['n_queries']:,} human
proteins against the proteomes of {n_rel} relatives from the Quest for Orthologs reference proteomes,
release 2020_04. Most of the human proteins are encoded on chromosome 6; the rest are immune
proteins (KIR and LILR receptors, CD1 and MR1, and β2-microglobulin). The copied tables do not
record how many are in each group. The run finished on 2026-09-13 on Stanford's Sherlock
cluster. It has {n_exp_long:,} of the {n_long:,} rows of <span class="mono">results.parquet</span>,
one per score. The leaderboard groups them into {n_rows:,} combinations of tool, setting, relative,
truth set, raw or dedup, and subset. Its cost is in <span class="mono">compute.parquet</span>. Both
tables were built by
<span class="mono">make leaderboard-tables</span> in {src['repo']} at commit
<a class="mono" href="https://github.com/{src['repo']}/commit/{src['commit']}">{src['commit'][:8]}</a>.
These {prov['n_queries']:,} proteins are not a random sample of the human proteome.</p>
<p>The immune supplement adds {n_group_rows:,} combinations from
<span class="mono">gene_groups/results.parquet</span>, scored from the December kmerseek pilot.
The <a href="gene-group-immune.html">dedicated immune page</a> also includes saved November
baseline calls. Those calls reproduced their original scores before immune scoring; no searches
were rerun. See <a href="gene-groups.html">membership and validation</a> for the separate sources,
input hashes and scoring rules. These supplements are not part of the historical row counts above.</p>

<h2 id="no-winner">No tool wins everywhere</h2>
<p>No tool wins everywhere. So this board ranks tools within a subset of the proteins (by
relative, identity, region length, disorder or feature type), and gives no overall score. Two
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

<h2 id="calls">From a search hit to a call</h2>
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
correct. A call of the right family that misses the region counts as wrong. The IoU is drawn as
bars on a protein line, with ends you can move, on <a href="explainers.html#iou">How the scores work</a>.</p>
<p>A true annotation is <b>reachable</b> when its family occurs somewhere in the relative's
proteome. A family the relative lacks cannot be copied from it by any tool.</p>

{('<h3 id="examples">Real examples</h3>' + gallery) if gallery else ""}

<h2 id="scores">The scores</h2>
<h3 id="fmax">Fmax</h3>
<p><b>Fmax</b> is the best balance of precision and recall a tool reaches at any score cutoff,
counted protein by protein as in the CAFA function-prediction challenge. At a cutoff \(t\), the
precision of protein \(i\) is its correct calls divided by all its calls scoring at least \(t\). Its
recall is the true annotations found divided by its true annotations. Precision is averaged over
the \(m(t)\) proteins with at least one call at or above \(t\). Recall is averaged over all \(n\)
proteins with an annotation, and counts every true annotation, whether or not the relative could
supply it:</p>
<p>\[\text{{Pr}}(t) = \frac{{1}}{{m(t)}}\sum_{{i}} \frac{{\text{{correct}}_i(t)}}{{\text{{calls}}_i(t)}}\]</p>
<p>\[\text{{Rc}}(t) = \frac{{1}}{{n}}\sum_{{i}} \frac{{\text{{found}}_i(t)}}{{\text{{true}}_i}}\]</p>
<p>\[F_{{\max}} = \max_t \frac{{2\,\text{{Pr}}(t)\,\text{{Rc}}(t)}}{{\text{{Pr}}(t)+\text{{Rc}}(t)}}\]</p>
<p>The cutoffs tried are 101 evenly spaced quantiles of the tool's call scores. Worked example:
phmmer searching zebrafish, Pfam truth set, raw calls, all proteins. At the best cutoff (bit score
on the tool's bit score) precision is {P:.4f} and recall is {R:.4f}. So
F = 2 × {P:.4f} × {R:.4f} / ({P:.4f} + {R:.4f}) = {f_check:.4f}, the Fmax in Table 1.</p>

<h3 id="auprc">AUPRC</h3>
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

<h3 id="iou">Median IoU</h3>
<p><b>Median IoU</b> is the middle IoU of all correct calls, with single-residue annotations left
out (an IoU against one residue says nothing about where the ends are). Worked example, same row:
{ex['median_iou_tp']:.3f}, so half of phmmer's correct calls on zebrafish overlap their true domain
by at least that much. A correct call on a region longer than one residue has an IoU of at least
0.5. So the run stores 0 only when there is no such call. Either there are no correct calls at
all, or the correct calls are on single residues only (the 1 aa length bin and the ACT_SITE,
BINDING and SITE features). The pages show the first case as <i>no correct calls</i> and the
second as <i>correct calls only on single residues</i>, never as 0. They tell the two apart by
Fmax: an Fmax above 0 means at least one call was correct.</p>

<h3 id="n">True instances</h3>
<p><b>True instances</b> (n) is the number of annotations on the human proteins in the subset,
reachable or not. Same row: {ex['n_truth_instances']:,}.</p>

<h3 id="cpu">Core-hours per 1,000 queries</h3>
<p><b>Core-hours</b> are taken from the run's Nextflow task records: the cores a task reserved
multiplied by its wall time, so a task that sat partly idle still counts all its cores. The tables
record them per tool and setting, summed over every relative searched, with building the databases
as separate rows. The leaderboard divides the search's core-hours by the number of relatives
searched and by the {cx['n_queries']} queries, times 1,000: the mean cost of searching one relative.
Worked example: phmmer reserved {cx['cores']} cores for {cx['wall_s']:,.0f} s over its
{cx['n_relatives']} searches. That is {cx['cores']} × {cx['wall_s']:,.0f} / 3,600 = {cpu_h:.4f}
core-hours, and {cpu_h:.4f} / {cx['n_relatives']} × 1,000 / {cx['n_queries']} = {per1k:.4f}
core-hours per 1,000 queries per relative. Peak RAM is the largest resident memory of any of
those tasks. The tool cards give the database builds separately.</p>
<p>Numbers marked <span class="prov measured">measured</span> come from these records, on Sherlock
(partition hns). No search used a GPU. ProstT5 has to turn sequences into 3Di shape letters
before it can search; that step ran on one GPU as part of building its databases, queries
included, and is on the ProstT5 card ({pr5['db_gpu_h']:.3g} GPU-hours over {pr5['db_n']}
databases), not in the per-query cost. Numbers marked
<span class="prov reported">reported</span> would come from a tool's submitter, on hardware they
name; none have been submitted yet.</p>

<h3 id="cost">Estimated cost</h3>
<p>The leaderboard estimates the cost for 50k proteins (20k protein-coding genes, 2.5 isoforms/gene).
Multiply the per-1,000-query calculation below by 50. This assumes search time scales linearly with query count.</p>
<p>\[\text{{cost\_usd\_est}} = \text{{CPU-hours}} \times r_\text{{cpu}} + \text{{GPU-hours}} \times r_\text{{gpu}}\]</p>
<p>per 1,000 queries. The default \(r_\text{{cpu}}\) = ${R_CPU:.6g} per CPU-hour is half of AWS's
on-demand price for a c7i.large (2 vCPU, $0.08925 per hour). The default \(r_\text{{gpu}}\) =
${R_GPU} per GPU-hour is a g5.xlarge (one NVIDIA A10G). Both are for US East (N. Virginia), Linux,
from the <a href="{PRICE_PAGE}">EC2 on-demand price page</a> (<a href="{PRICE_FILE}">price
file</a>, published 2026-10-12, read 2026-10-15). A core-hour is priced as one CPU-hour. Memory is not
priced. Worked example: {per1k:.4f} × {R_CPU:.6g} + 0 ×
{R_GPU} = ${cost:.5f} for phmmer against zebrafish. Change either price on the leaderboard page.</p>

<h2 id="truth">Truth sets</h2>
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

<h2 id="dedup">Dedup against raw</h2>
<p><b>Raw</b> keeps every call a tool makes. One human region that matches 300 mouse kinases
becomes 300 kinase calls on nearly the same residues, and all but one count as wrong.
<b>Dedup</b> merges calls of the same family on the same human protein that overlap each other with
an IoU of 0.5 or more, keeping the highest-scoring one. Two copies of a domain side by side
barely overlap, so both are kept. Comparing the two separates finding a domain from reporting it many times.
For phmmer on zebrafish (Pfam, all proteins): Fmax {ex['fmax']:.3f} raw and {ded['fmax']:.3f} dedup.
The same calls drawn raw and after dedup, on a made-up protein: <a href="explainers.html#dedup">How the scores work</a>.</p>

<h2 id="subsets">Subsets of the proteins</h2>
<p>The tables call each subset a stratum. There are four ways to cut the proteins:</p>
<ul>
<li><b>Nearest reviewed relative, % identity</b>: for each human domain, the percent identity to the
closest domain of the same family in the relative. Bins: 0–20, 20–30, 30–40, 40–60 and 60–100%. A
domain whose family is absent from the relative is "no same-family domain".</li>
<li><b>Nearest reviewed relative, Mya</b>: the relative searched, labelled with how many million
years ago its line split from ours: the pairwise divergence time from human in
<a href="https://timetree.org/">TimeTree 5</a>, rounded to the nearest million years. TimeTree
gives no time for human and a bacterium, so E. coli has none.</li>
<li><b>Region type and length</b>: the length of the annotated region, in residues. Bins up to 60
aa are short features; 61 aa and up is the size of a folded domain. Whole-protein annotations
were not scored in this run.</li>
<li><b>Disorder</b>: the mean AlphaFold confidence (pLDDT, 0–100) of the human protein. Low pLDDT
marks regions without a fixed shape.</li>
<li><b>Feature type</b>: the Swiss-Prot feature key, for the Swiss-Prot truth set only.</li>
</ul>
<p>The run computed each subset on its own, so two subsets cannot be combined; a combination with
no row shows × and "not run".</p>
{query_strata_section(query_strata_counts(Path(DATA_DIR)), res)}

{no_search_section(base)}
{scope40_rules.section(Path(DATA_DIR))}
<h2 id="weak-hits">Can a tool's weak hits be trusted?</h2>
<p>A separate test from the benchmark above, on the dark set of the kmerseek analysis
(<a href="https://github.com/seanome/2024-kmerseek-analysis/pull/133">PR 133</a>,
<a href="https://github.com/seanome/2024-kmerseek-analysis/pull/163">PR 163</a>).
Each protein of four species (human, <i>C. elegans</i>, <i>S. cerevisiae</i>,
<i>B. burgdorferi</i>) was searched against Swiss-Prot with the species' own clade removed.
A protein is dark when no phmmer, jackhmmer or MMseqs2 hit has E ≤ 1, placed otherwise; only
proteins with a known Pfam family count. A tool's best hit on a protein (smallest E-value) is
right when the target's Swiss-Prot entry lists a Pfam family the query has, and the stretch of
the query the hit covers overlaps a Pfam domain of that family on the query by at least one
residue. n counts the best hits whose target has any Pfam family. The share right is given with
a 95% Wilson interval, and grey under 30 judged hits. For the sequence tools the stretch of the
query comes from aligning the query to its best target again with phmmer, because their hit
files keep only the target's positions. kmerseek ran many settings (alphabet, k and scaled). The
one shown for each species was picked on one half of the proteins, split by the accession. It
is scored here on the other half, and so are the other tools. <i>Botryllus</i> is left out: it has no Pfam
annotation. hhblits, one-round MMseqs2, hmmscan, Foldseek and ProstT5 have no dark-set run yet.</p>
<h2 id="checks">Checks on this site</h2>
<p>A headless browser renders every filter combination and confirms that each × on the
leaderboard is a missing row in results.parquet, and that every number matches the tables. The
source table checksums are in <span class="mono">data/SOURCE.json</span> of the site repository.</p>
<h2 id="experiments">Experiments in the tables</h2>
<p>The tables hold {n_long:,} rows from {len(exps)} experiments; the coverage page counts all of
them. Their ids: {", ".join(f'<span class="mono">{esc(e)}</span>' for e in exps)}.</p>
</div>
<link rel="stylesheet" href="assets/katex/katex.min.css">
<script defer src="assets/katex/katex.min.js"></script>
<script defer src="assets/katex/contrib/auto-render.min.js"
 onload="renderMathInElement(document.body,{{delimiters:[{{left:'\\[',right:'\\]',display:true}},{{left:'\\(',right:'\\)',display:false}}]}})"></script>
"""
    return layout("Methods", "methods", body, src,
                  head='<script defer src="assets/figures.js"></script>' if gallery else "",
                  description="How each score is defined and computed, how the truth sets were built, and what dedup means.")


def page_pileup(src: dict, res: pl.DataFrame, prov: dict, data: dict, check: dict, ro: dict) -> str:
    regions = data["regions"]
    import statistics
    med_len = statistics.median(r["len"] for r in regions)
    n_all = len(regions)
    n_past = sum(r["past_end"] for r in regions)
    n_in = n_all - sum(1 for r in regions if r["s"] > r["plen"])
    n_fam = len({r["fam"] for r in regions})
    n_prot = len({r["acc"] for r in regions})
    past = "".join(f'<li>{r["acc"]} {r["fam"]}: {r["s"]}–{r["e"]} on a {r["plen"]} aa sequence</li>'
                   for r in regions if r["past_end"])
    km = best_by(res, tool="kmerseek", truth_set="pfam", calls="raw", species="zebrafish",
                 stratum_axis="all").sort(["fmax", "setting"], descending=[True, False]).row(0, named=True)
    # One panel per tool by default: its only setting, or kmerseek's setting with the highest
    # Fmax against zebrafish. Figure 10 draws the same panels.
    default = [(q["tool"], q["setting"]) for q in data["panels"]
               if q["tool"] != "kmerseek" or q["setting"] == km["setting"]]
    hist = [{"tool": t, "setting": st} for t, st in default]
    early = {}
    for h in hist:
        pnl = next(q for q in data["panels"] if q["tool"] == h["tool"] and q["setting"] == h["setting"])
        ds = [row["d"] for row in pnl["rows"] if row["d"] is not None]
        h["n"] = len(ds)
        early[h["tool"]] = sum(d < -100 for d in ds) / len(ds)
    aligners = [t for t, _ in default if TOOLS[t]["kind"] in ("letters", "profiles", "shapes")]
    lo_t = min(aligners, key=lambda t: early[t]); hi_t = max(aligners, key=lambda t: early[t])
    # The page's lead sentence, from the same readouts the page computes (scripts/pileup.py).
    R = {k: v["all_domains"] for k, v in ro["panels"].items()}
    al = [R[f"{t}|{st}"] for t, st in default if t in aligners]
    kr = R[f"kmerseek|{km['setting']}"]
    hs = R.get("hmmscan|direct")
    lead = (f"The {len(al)} aligners cover {100 * min(a['mean_coverage_inside'] for a in al):.0f}% to "
            f"{100 * max(a['mean_coverage_inside'] for a in al):.0f}% of each domain on average, and also "
            f"{100 * min(a['mean_coverage_flanks'] for a in al):.0f}% to {100 * max(a['mean_coverage_flanks'] for a in al):.0f}% "
            "of the 100 residues either side: their calls run well past the domain's ends. "
            f"kmerseek ({esc(setting_label('kmerseek', km['setting']))}, its best setting by Fmax) misses "
            f"{100 * kr['missed_fraction']:.0f}% of the domains.")
    if hs:
        lead += (f" hmmscan, graded on its own models, covers {100 * hs['mean_coverage_inside']:.0f}% inside "
                 f"and {100 * hs['mean_coverage_flanks']:.0f}% of the flanks.")
    scores = {t: ("region_enrichment (shared k-mers over the number expected by chance)" if t == "kmerseek" else "bit score")
              for t in TOOLS}
    words = {f'{q["tool"]}|{q["setting"]}': setting_words(q["tool"], q["setting"]) for q in data["panels"]}
    labels = {f'{q["tool"]}|{q["setting"]}': setting_label(q["tool"], q["setting"]) for q in data["panels"]}
    meta = {
        "kinds": {k: v["color"] for k, v in KINDS.items()},
        "names": {t: TOOLS[t]["name"] for t in TOOLS}, "words": words, "labels": labels, "scores": scores,
        "median_len": med_len, "focus_default": "hmmer3_phmmer", "hist": hist,
        "default_panels": [f"{t}|{st}" for t, st in default],
    }
    curve_key = ('<svg width="28" height="10" aria-hidden="true"><line x1="1" y1="5" x2="27" y2="5" stroke="var(--k-letters)" stroke-width="2"/></svg>'
                 ' share of all domains covered, in the tool\'s colour')
    cap_key = ('<svg width="28" height="10" aria-hidden="true"><line x1="1" y1="5" x2="27" y2="5" stroke="var(--ink)" stroke-width="1.2"/></svg>'
               ' thin line: the same, one domain per Pfam family')
    body = f"""
<h1>Region pile-up</h1>
<p class="lede">Where each tool's calls fall around {n_all:,} known Pfam domains on {n_prot:,} human
proteins, searching the zebrafish proteome ({mya_label(SPECIES_MYA["zebrafish"]):,} million years since the split).</p>
<p class="verdict" id="pu-lead">{lead}</p>
<p id="pu-loading" class="muted">Loading {len(data["panels"])} panels…</p>
<figure>
<figcaption><b>Figure 9.</b> Calls piled up around each domain, one panel per tool. Top of each panel:
the share of domains covered at each position, from 100 residues before the domain's start to 100
after its end. Below: every domain as a row; stronger colour means more of the rows there are covered.
Click a panel to draw it full size below.
<button type="button" class="chip" id="pu-all" aria-pressed="false">Show all {len(data["panels"])} settings</button></figcaption>
<div class="legend" aria-label="Key to Figure 9">
<span class="item">{curve_key}</span><span class="item">{cap_key}</span>
<span class="item"><svg width="14" height="12" aria-hidden="true"><line x1="7" y1="0" x2="7" y2="12" stroke="var(--muted)" stroke-dasharray="3 2"/></svg> the domain's start and end</span>
<span class="item"><span class="sw" style="background:var(--surface);border:1px solid var(--hair)"></span> not covered</span>
<span class="item"><span class="sw" style="background:var(--null)"></span> past the protein's end</span>
</div>
<div id="pu-grid" class="pu-grid"></div>
</figure>
<details class="prose pu-howto"><summary>How to read a panel: covered, missed, inside, flanks, edge sharpness</summary>
<p>A <b>call</b> is a stretch of a human protein that a tool matched to a zebrafish protein carrying a
Pfam domain. It names that domain and spans the whole matched stretch, which can be much wider than
the domain. A residue is <b>covered</b> when a call naming that row's own Pfam family spans it, at any
score the tool reported (E-value cutoff 10). Covered does not mean correctly placed: a call that runs
far past the domain still covers it.</p>
<p>Each row shows 100 residues before the domain, then the domain stretched or squeezed into 100
equal steps, then 100 residues after it, as deepTools does for genes. The median domain is
{med_len:.0f} aa, so one step is about {med_len / 100:.1f} aa.</p>
<p>The numbers under each panel: <b>missed</b> is the share of domains with no covered residue inside
(lower is better). <b>Inside</b> is the mean coverage inside the domain (higher is better).
<b>Flanks</b> is the mean coverage in the 100 residues either side; for placing domain ends lower is
better, though a second copy of the same domain nearby counts as covered too. <b>Edge sharpness</b>
is how many residues the curve takes to fall from 0.8 to 0.2 at each end of the domain: fewer
residues means a sharper edge. "None" means the curve never reaches 0.8 inside the domain, or never
falls to 0.2 within 100 residues outside it; the chosen panel below says which.</p>
<p>Rows from one protein or one family are not independent, so the thin line repeats the curve
with one domain per Pfam family ({n_fam:,} families).</p>
</details>
<figure>
<figcaption><b>Figure 9, chosen panel:</b> <span id="pu-ftitle"></span>. <span id="pu-caption-numbers"></span>
Hover a row to see its protein, domain, coordinates, calls and residues.</figcaption>
<div class="metricpick" role="group" aria-label="Row order">
<span>Order rows (in every panel) by:</span>
<button type="button" class="chip" data-sort="coverage">coverage in this panel</button>
<button type="button" class="chip" data-sort="identity">% identity to zebrafish</button>
<button type="button" class="chip" data-sort="length">domain length</button>
<button type="button" class="chip" data-sort="plddt">mean pLDDT</button>
</div>
<div class="legend" aria-label="Key to the chosen panel">
<span class="item"><span class="sw" style="background:var(--strip-a)"></span><span class="sw" style="background:var(--strip-b)"></span>
left strip: rows from one protein share a shade</span>
<span class="item">Colour by: <button type="button" class="chip" data-color="coverage">covered or not</button>
<button type="button" class="chip" data-color="score">call score</button></span>
<span class="item" id="pu-scorebar" hidden><span class="name"></span><span class="lo mono"></span><span class="bar"></span><span class="hi mono"></span>
highest score of the calls over the residue, 5th to 95th percentile of this tool's scores</span>
</div>
<div class="plotbox pu-focus">
<svg id="pu-fcurve" class="pu-fcurve" role="img" aria-label="share of domains covered at each position"></svg>
<div class="pu-scroll"><canvas id="pu-fheat" class="pu-fheat" aria-label="one row per domain"></canvas>
<div id="pu-tip" class="tip pu-tip" hidden></div></div>
</div>
<p id="pu-fro" class="prose muted"></p>
<p class="axisnote">Identity is the best pairwise identity between the human domain and any zebrafish
domain of its family. Domains with no such domain, or no matching AlphaFold model, sort last.</p>
</figure>
<h2>Where calls start</h2>
<figure>
<figcaption><b>Figure 10.</b> Among the aligners, {100 * early[lo_t]:.0f}% ({esc(TOOLS[lo_t]["name"])}) to
{100 * early[hi_t]:.0f}% ({esc(TOOLS[hi_t]["name"])}) of calls start more than 100 residues before the
domain, because a call spans the whole matched stretch. hmmscan's calls start on the domain, whose
ends its own models define. Each panel is one tool. For each domain with a call, it takes the call
that overlaps the domain most (ties to the higher score, then the earlier start). It plots that
call's first residue minus the domain's first residue, as a share of the tool's domains with a call
(n on the panel), in 5-residue steps. The end bins hold everything beyond 100 residues. kmerseek is drawn at
{esc(setting_label("kmerseek", km["setting"]))} (<span class="mono">{esc(km["setting"])}</span>). All panels share one
vertical scale except hmmscan's, whose peak near 1 would flatten the rest. Where calls end is not drawn.</figcaption>
<div class="legend" aria-label="Key to Figure 10"><span class="item"><svg width="28" height="10" aria-hidden="true"><line x1="1" y1="5" x2="27" y2="5" stroke="var(--k-letters)" stroke-width="2"/></svg> this panel's tool, in its colour</span>
<span class="item"><svg width="28" height="10" aria-hidden="true"><line x1="1" y1="5" x2="27" y2="5" stroke="var(--hair)" stroke-width="1.5"/></svg> the other tools, for comparison</span>
<span class="item"><svg width="14" height="12" aria-hidden="true"><line x1="7" y1="0" x2="7" y2="12" stroke="var(--muted)" stroke-dasharray="3 2"/></svg> 0: the call starts on the domain's first residue</span></div>
<div id="pu-hist" class="pu-hist" role="group" aria-label="call start minus domain start, one panel per tool"></div>
</figure>
<h2>Counts and sources</h2>
<div class="prose muted">
<p>{n_in:,} of the {n_all:,} domains have at least one residue inside their protein's sequence; the
readouts use those. With one domain per Pfam family ({n_fam:,} families), the domain kept is the
first by protein accession, then start. {n_past} Pfam domains run partly or wholly past the end of
the protein sequence this run searched, so their Pfam coordinates belong to a different version of
the sequence.</p>
<details><summary>The {n_past} domains that run past their protein's end</summary><ul class="mono">{past}</ul></details>
<p>The pile-up's own tables (domains and calls) come from {src['repo']} at commit
<a class="mono" href="https://github.com/{src['repo']}/commit/{src['pileup_commit']}">{src['pileup_commit'][:8]}</a>
(<span class="mono">results/leaderboard/pileup</span>).</p>
</div>
<script type="application/json" id="pu-meta">{json.dumps(meta)}</script>
<script src="assets/pileup.js"></script>
"""
    return layout("Region pile-up", "pileup", body, src,
                  description="Where each tool's calls fall around known Pfam domains, residue by residue.")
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



def fmt_date(d):
    if not d:
        return ""
    y, m, dd = d[:10].split("-")
    return f"{int(dd)} {['Jan','Feb','Mar','Apr','May','Jun','Jul','Aug','Sep','Oct','Nov','Dec'][int(m) - 1]} {y}"


# Claim status marks. The grey x is kept for "not run" across the site, so a disproved
# claim gets its own mark.
MARK = {"alive": "●", "untested": "○", "retired": "⊘"}
STATUS_WORDS = {"alive": "Holds", "untested": "Not yet tested", "retired": "Disproved"}


def plain_refs(text: str) -> str:
    """"nb 239" -> "notebook 239" in text shown to readers."""
    return re.sub(r"\bnb (\d{3})", r"notebook \1", text)


def claims_card(cl: dict, up: str = "") -> str:
    """One tool's claims, as resolved by scripts/claims.py, grouped by where they stand: the
    claim, the result that would disprove it, the verdict with its number, and the evidence."""
    c = cl["counts"]
    pills = (f'<span class="cl-pill alive">{MARK["alive"]} {c["alive"]} hold{"s" if c["alive"] == 1 else ""}</span>'
             f'<span class="cl-pill untested">{MARK["untested"]} {c["untested"]} not yet tested</span>'
             f'<span class="cl-pill retired">{MARK["retired"]} {c["retired"]} disproved</span>'
             + (f'<span class="cl-pill plain">last disproved {fmt_date(cl["last_kill"])}</span>' if cl["last_kill"] else ""))
    groups = []
    for status in ("alive", "untested", "retired"):
        rows = []
        for x in [x for x in cl["claims"] if x["status"] == status]:
            ev = x.get("evidence") or {}
            href = ev.get("href", "")
            if href and not href.startswith("http"):
                href = up + href
            when = f' {fmt_date(x["date"])}' if status == "retired" and x.get("date") else ""
            verdict = f'<span class="cl-st {status}">{STATUS_WORDS[status].lower()}{when}</span> · {esc(plain_refs(x["verdict"]))}'
            if href:
                verdict += f' · <a href="{esc(href)}">{esc(plain_refs(ev["label"]))}</a>'
            ctx = "".join(f'<li>{esc(plain_refs(k["label"]))}: <span class="mono">{esc(k["text"])}</span></li>' for k in x["context"])
            more = (f'<details class="cl-more"><summary>Scope and related numbers</summary>'
                    f'<p>{esc(plain_refs(x.get("scope") or ""))}</p><ul>{ctx}</ul>'
                    + (f'<p class="muted">Source: <span class="mono">{esc(x["source"])}</span></p>' if x.get("source") else "")
                    + '</details>')
            au = x.get("author_claim")
            words = (f'<div class="cl-kill">The authors\' words: &ldquo;{esc(au["quote"])}&rdquo; '
                     f'(<a href="{esc(au["url"])}">{esc(au["url"].split("://", 1)[1].rstrip("/"))}</a>, '
                     f'fetched {fmt_date(au["fetched"])})</div>') if au else ""
            rows.append(f'<li class="cl-row" data-status="{status}"><span class="cl-mark" aria-hidden="true">{MARK[status]}</span>'
                        f'<div><div class="cl-claim">{esc(plain_refs(x["claim"]))}</div>{words}'
                        f'<div class="cl-kill">Disproved if: {esc(plain_refs(x["kill"]))}</div>'
                        f'<div class="cl-verdict">{verdict}</div>{more}</div></li>')
        if rows:
            groups.append(f'<h3 class="cl-group">{MARK[status]} {STATUS_WORDS[status]} ({len(rows)})</h3>'
                          f'<ul class="cl-rows">{"".join(rows)}</ul>')
    return f"""<section class="cl-card" aria-label="Claims about {esc(cl['title'])}">
<div class="cl-head"><h2 class="cl-title">{esc(cl['title'])}</h2>
<span class="cl-file"><a class="mono" href="{up}claims/{cl['tool']}.yaml">claims/{cl['tool']}.yaml</a>, updated {fmt_date(cl['updated'])}</span></div>
<div class="cl-pills">{pills}</div>
<p class="cl-sub">each row: the claim, the result that would disprove it, the verdict with its number, the evidence</p>
{"".join(groups)}
<div class="cl-buttons"><a class="cl-btn" href="{up}claims-schema.html">claims.yaml schema ↗</a>
<a class="cl-btn" href="{up}claims-schema.html#badge">badge and CI check ↗</a></div>
</section>"""


def md_inline(text: str) -> str:
    """Escape, then show `code` and **bold** from a quoted source as the source shows them."""
    t = esc(plain_refs(" ".join(text.split())))
    t = re.sub(r"`([^`]+)`", r"<code>\1</code>", t)
    return re.sub(r"\*\*([^*]+)\*\*", r"<b>\1</b>", t)


def fm_row(r: dict, show_tool: bool = False) -> str:
    """One known failure mode: the finding, its number, its status, what to do, and (folded)
    the quotes from each source, the run and the commit."""
    status = "open" if not r["fixed"] else r["status"]
    num = (f'<span class="fm-num">{esc(r["number"])}</span>' if r["number"] is not None
           else f'<span class="muted">{esc(r["number_note"])}</span>')
    prs = ", ".join(f'<a href="{esc(p["url"])}">{esc(("" if p["repo"] == REPO else p["repo"] + " ") + "PR " + str(p["number"]))}</a>'
                    for p in r["pr"])
    quotes = "".join(f'<blockquote class="fm-quote">{md_inline(ev["quote"])}'
                     f'<footer><a href="{esc(ev["url"])}">{esc(ev["source"])}</a></footer></blockquote>'
                     for ev in r["evidence"])
    commit = (f' · commit <a class="mono" href="{esc(r["commit"]["url"])}">{esc(r["commit"]["sha"][:8])}</a>'
              f' in {esc(r["commit"]["repo"])}' if r["commit"] else "")
    tool = f'<span class="fm-tool">{esc(r["tool_name"])}</span> ' if show_tool else ""
    others = [TOOLS[t]["name"] for t in r["shown_on_cards"] if t != r["tool"]]
    also = (f'<div class="fm-meta">Also on the cards of: {esc(", ".join(others))}</div>' if others else "")
    tools_attr = " ".join(dict.fromkeys([r["tool"]] + r["shown_on_cards"]))
    return (f'<li class="fm-row" data-tool="{esc(tools_attr)}" data-fixed="{"fixed" if r["fixed"] else "open"}" id="fm-{esc(r["tool"])}-{esc(r["id"])}">'
            f'<div class="fm-finding">{tool}{md_inline(r["finding"])}</div>'
            f'<div class="fm-meta"><span class="fm-st">{esc(status)}</span> · the number: {num} · reported {fmt_date(r["date"])} in {prs}</div>'
            f'{also}<div class="fm-do"><b>What to do:</b> {md_inline(r["what_to_do"])}</div>'
            f'<details class="fm-more"><summary>The source text, the run and its commit</summary>{quotes}'
            f'<p>Run: {md_inline(r["run"])}{commit}</p></details></li>')


def fm_section(tool: str, rows: list[dict], up: str = "") -> str:
    """The "Known failure modes" section of a tool card: the entries from failure_modes/,
    including those another tool's file shares with this card, or "none recorded yet"."""
    mine = [r for r in rows if tool in r["shown_on_cards"]]
    own = (ROOT_DIR / "failure_modes" / f"{tool}.yaml").exists()
    file_line = (f'<a class="mono" href="{up}failure_modes/{tool}.yaml">failure_modes/{tool}.yaml</a>' if own
                 else f'no <span class="mono">failure_modes/{tool}.yaml</span> yet')
    inner = (f'<ul class="fm-rows">{"".join(fm_row(r, show_tool=r["tool"] != tool) for r in mine)}</ul>' if mine
             else '<p class="fm-none">None recorded yet.</p>')
    return f"""<section class="cl-card fm-card" id="failure-modes" aria-label="Known failure modes of {esc(TOOLS[tool]['name'])}">
<div class="cl-head"><h2 class="cl-title">Known failure modes</h2><span class="cl-file">{file_line}</span></div>
<p class="cl-sub">each row: how it fails, the number from the run that showed it, and the PR that reports it. Each quote is checked against its source on every push.</p>
{inner}
<div class="cl-buttons"><a class="cl-btn" href="{up}failure-modes.html">All known failure modes ↗</a></div>
</section>"""


def page_failure_modes(src: dict, fm: dict) -> str:
    rows = fm["entries"]
    tools = sorted({(r["tool"], r["tool_name"]) for r in rows}
                   | {(t, TOOLS[t]["name"]) for r in rows for t in r["shown_on_cards"]}, key=lambda x: x[1].lower())
    chips_t = '<button type="button" class="chip" data-f="" aria-pressed="true">any</button>' + "".join(
        f'<button type="button" class="chip" data-f="{esc(t)}" aria-pressed="false">{esc(n)}</button>' for t, n in tools)
    chips_s = ('<button type="button" class="chip" data-f="" aria-pressed="true">any</button>'
               '<button type="button" class="chip" data-f="open" aria-pressed="false">open</button>'
               '<button type="button" class="chip" data-f="fixed" aria-pressed="false">fixed</button>')
    n_fixed = sum(r["fixed"] for r in rows)
    body = f"""<h1>Known failure modes</h1>
<p class="lede">Ways each tool is known to fail, each with the run that showed it and a source you can
open. {len(rows)} entries, shown on {len(tools)} tools and inputs; {len(rows) - n_fixed} open, {n_fixed} fixed.</p>
<details class="choices tc-filters" open><summary><span class="choices-label">Filter the entries</span>
<span class="choices-now" id="fm-count"></span></summary>
<div class="tc-fbox"><div class="tc-frow" role="group" aria-label="Tool or input" data-key="tool"><span class="tc-flab">Tool or input</span>{chips_t}</div>
<div class="tc-frow" role="group" aria-label="Status" data-key="fixed"><span class="tc-flab">Status</span>{chips_s}</div></div></details>
<p class="prose muted">Each entry is one item of a file <span class="mono">failure_modes/&lt;tool&gt;.yaml</span>
(<a class="mono" href="failure_modes/schema.json">schema</a>). On every push,
<span class="mono">scripts/failure_modes.py --check</span> fetches each source from GitHub and fails if a
quote is not in it character for character, or if a number in the finding is not in a quote. An
entry shows on its tool's card; an entry about an input (the Pfam truth set, the AlphaFold models)
shows only here.</p>
<section class="cl-card fm-card"><ul class="fm-rows" id="fm-rows">{"".join(fm_row(r, show_tool=True) for r in rows)}</ul>
<p class="fm-none" id="fm-empty" hidden>None recorded yet for this choice.</p></section>
<script>
(function () {{
  const rows = [...document.querySelectorAll("#fm-rows .fm-row")], count = document.getElementById("fm-count");
  const want = {{}};
  function apply() {{
    let n = 0;
    for (const r of rows) {{
      const ok = Object.entries(want).every(([k, v]) => !v || r.dataset[k].split(" ").includes(v));
      r.hidden = !ok; n += ok;
    }}
    count.textContent = "showing " + n + " of " + rows.length + " entries";
    document.getElementById("fm-empty").hidden = n > 0;
  }}
  document.querySelectorAll(".tc-frow").forEach((row) => row.querySelectorAll(".chip").forEach((b) => b.addEventListener("click", () => {{
    want[row.dataset.key] = b.dataset.f;
    row.querySelectorAll(".chip").forEach((x) => x.setAttribute("aria-pressed", x === b));
    apply();
  }})));
  apply();
}})();
</script>"""
    return layout("Known failure modes", "failure-modes", body, src,
                  description="Ways each protein annotation tool is known to fail, each with the run that showed it and a quoted source.")


def page_claims(src: dict, cards: list[dict]) -> str:
    quoted = [c["title"] for c in cards if any("author_claim" in x for x in c["claims"])]
    who = ("Only kmerseek has filed claims so far." if [c["tool"] for c in cards] == ["kmerseek"]
           else f"{len(cards)} tools have claims here. The claims for {', '.join(quoted)} quote the "
                f"authors' own paper, README or website, with the link; kmerseek's are ours.")
    body = f"""<h1>Claims</h1>
<p class="lede">What each tool's authors claim, the result that would disprove each claim, and where
it stands. {who}</p>
<div class="legend" aria-label="Key to the claims"><span class="item">{MARK["alive"]} holds: its test ran and did not disprove it</span>
<span class="item">{MARK["untested"]} not yet tested: the test has not run, or the data cannot decide it</span>
<span class="item">{MARK["retired"]} disproved: the test disproved it</span></div>
<p class="prose muted">The build recomputes every verdict from the tables or checks it against the
recorded notebook output, so nothing on a card is typed in by hand.</p>
{"".join(claims_card(c) for c in cards)}"""
    return layout("Claims", "claims", body, src, description="Each tool's claims, the result that would disprove each one, and its verdict.")


# The made-up example on explainers.html. The page's widgets compute every number from it, and
# tests/check_explainers.py recomputes them in Python. Coordinates are residues, inclusive;
# scores are the tool's score, higher meaning more confident. Family names are only labels.
TOY = {
    "note": "A made-up example for explaining the scores. Not benchmark data.",
    "proteins": {
        "A": {"name": "protein A", "short": "A", "length": 400,
              "true": [{"family": "PH", "start": 20, "end": 120},
                       {"family": "SH2", "start": 150, "end": 230},
                       {"family": "SH3", "start": 280, "end": 340}],
              "calls": [{"id": "a1", "family": "PH", "start": 25, "end": 118, "score": 95},
                        {"id": "a2", "family": "SH2", "start": 155, "end": 228, "score": 80},
                        {"id": "a3", "family": "PH", "start": 30, "end": 115, "score": 70},
                        {"id": "a4", "family": "PDZ", "start": 160, "end": 225, "score": 55},
                        {"id": "a5", "family": "SH3", "start": 285, "end": 338, "score": 40},
                        {"id": "a6", "family": "SH3", "start": 200, "end": 260, "score": 25},
                        {"id": "a7", "family": "PH", "start": 22, "end": 120, "score": 15}]},
        "B": {"name": "protein B", "short": "B", "length": 600,
              "true": [{"family": "Ig", "start": s, "end": s + 90} for s in (20, 130, 240, 350, 460)],
              "calls": [{"id": f"b{i + 1}", "family": "Ig", "start": s + 2, "end": s + 88, "score": sc}
                        for i, (s, sc) in enumerate(zip((20, 130, 240, 350, 460), (60, 58, 52, 50, 45)))]},
    },
    "iou": {"length": 200, "true": {"start": 10, "end": 109}, "call": {"start": 30, "end": 129}},
}


def legend_svg(kind: str) -> str:
    """Small key marks for the explainer figures, drawn with the same classes as the figures."""
    inner = {
        "true": '<line x1="0" y1="8" x2="30" y2="8" class="ex-backbone"/><rect x="7" y="2" width="16" height="12" rx="2" class="ex-true"/>',
        "kept": '<rect x="2" y="3" width="26" height="10" rx="2" class="ex-kept"/>',
        "drop": '<rect x="2" y="3" width="26" height="10" rx="2" class="ex-drop"/>',
        "cut": '<line x1="15" y1="0" x2="15" y2="16" class="ex-cut"/>',
        "ring": '<circle cx="15" cy="8" r="6" class="ex-ring"/>',
        "dot": '<circle cx="15" cy="8" r="4" class="ex-dot"/>',
        "dot-off": '<circle cx="15" cy="8" r="4" class="ex-dot-off"/>',
        "area": '<rect x="2" y="2" width="26" height="12" class="ex-area"/>',
        "area-off": '<rect x="2" y="2" width="26" height="12" class="ex-area-off"/>',
        "line": '<path d="M1,12 H10 V6 H20 V3 H29" class="ex-line"/>',
        "bracket": '<path d="M2,4 V11 H28 V4" class="ex-bracket"/>',
        "your": '<circle cx="15" cy="8" r="4.5" class="ex-ring-small"/>',
        "median": '<line x1="15" y1="0" x2="15" y2="16" class="ex-median"/>',
    }[kind]
    return f'<svg width="30" height="16" viewBox="0 0 30 16" aria-hidden="true">{inner}</svg>'


def page_explainers(src: dict, comp: pl.DataFrame) -> str:
    cx = comp.filter((pl.col("tool") == "hmmer3_phmmer") & (pl.col("species") == "zebrafish")).row(0, named=True)
    per1k = cx["cores"] * cx["wall_s"] / 3600 / cx["n_relatives"] * 1000 / cx["n_queries"]
    li = lambda kind, words: f'<span class="item">{legend_svg(kind)} {words}</span>'  # noqa: E731
    glyphs = '<span class="item"><b>✓</b> correct</span><span class="item"><b>✗</b> wrong</span>'
    toy_json = json.dumps(TOY, separators=(",", ":")).replace("</", "<\\/")
    body = r"""<h1>How the scores work</h1>
<p class="lede">The leaderboard ranks tools by three scores and one cost. Each section below
works one of them through on a made-up protein that you can change. Every number in Figures 4 to
7 is computed in your browser from that made-up example, not from the benchmark.</p>
<nav class="toc" aria-label="Contents"><b>Contents</b>
<ol><li><a href="#example">The made-up example</a></li>
<li><a href="#fmax">Fmax: the best single score cutoff</a> (Figure 4)</li>
<li><a href="#auprc">AUPRC: every cutoff at once</a> (Figure 5)</li>
<li><a href="#iou">Median IoU: are the ends in the right place?</a> (Figure 6)</li>
<li><a href="#dedup">Raw or dedup: one domain, many calls</a> (Figure 7)</li>
<li><a href="#cost">Cost: core-hours, GPU-hours and the price of an hour</a> (Figure 8)</li></ol></nav>

<h2 id="example">The made-up example</h2>
<div class="prose">
<p>Protein A is 400 residues (aa) long and has three true domains: the known annotations a tool
should find. A tool searched it and made seven <b>calls</b>. A call is a region the tool says
carries a domain of a given family, copied from a protein of the relative it searched. Each call
has the tool's <b>score</b>: higher means the tool is more sure. The family names are only labels.</p>
<p>A call is <b>correct</b> when it names the family of a true domain and overlaps that domain
with an IoU of at least 0.5 (Figure 6 shows IoU). Each true domain can be found once. If two calls
find the same domain, the higher-scoring one is correct and the other counts as wrong, as on the
leaderboard.</p>
<p>In this example every domain can be found in the relative, and every call lies on an annotated
part of the protein. So the small differences in what Fmax and AUPRC count (see
<a href="methods.html">Methods</a>) do not arise here.</p>
</div>

<h2 id="fmax">Fmax: the best single score cutoff</h2>
<div class="prose">
<p>To use a tool's calls you pick a <b>score cutoff</b>: you keep every call scoring at least that
much and drop the rest. At a cutoff, <b>precision</b> is the share of kept calls that are correct.
<b>Recall</b> is the share of true domains that a kept, correct call found. A high cutoff keeps
few calls, mostly correct; a low cutoff finds more domains but keeps more wrong calls. <b>F</b>
combines the two into one number, high only when both are high:</p>
<p>\[F = \frac{2 \times \text{precision} \times \text{recall}}{\text{precision} + \text{recall}}\]</p>
<p><b>Fmax</b> is the highest F over all cutoffs: the score of the tool at its best single cutoff.
Move the slider in Figure 4 to try each cutoff.</p>
</div>
<figure class="ex-fig" id="fig1">
<figcaption><span class="ex-made-up">made-up example</span><b>Figure 4.</b> Fmax on protein A. <details class="capmore"><summary>How to read Figure 4</summary>Top: the
protein as a line with its three true domains as boxes. Each call is a bar below it, at the
residues it covers, labelled with its family and score. Bottom: F at each cutoff. Move the cutoff
and read off which calls are kept and what F they give; the ring marks the highest F, which is the
Fmax.</details></figcaption>
<div class="ex-legend" aria-label="Key to Figure 4">
@@LEG1@@
</div>
<div class="ex-controls">
<label for="f1-cut"><span>Score cutoff: keep calls scoring at least <span class="v mono" id="f1-t"></span></span>
<input type="range" id="f1-cut" min="0" max="100" step="1" value="50"></label>
<button type="button" class="chip" id="f1-go">Go to the best cutoff</button>
</div>
<div class="ex-tiles" id="f1-read" aria-live="polite">
<div class="ex-tile"><span class="ex-tl">Calls kept</span><span class="ex-tv" id="f1-kept"></span>
<span class="ex-ts"><span class="v" id="f1-correct"></span> of them correct</span></div>
<div class="ex-tile"><span class="ex-tl">Precision</span><span class="ex-tv" id="f1-p"></span>
<span class="ex-ts">correct ÷ kept: how many of the kept calls are right</span></div>
<div class="ex-tile"><span class="ex-tl">Recall</span><span class="ex-tv" id="f1-r"></span>
<span class="ex-ts">domains found ÷ true domains = <span class="v" id="f1-found"></span> ÷ <span class="v" id="f1-ntrue"></span></span></div>
<div class="ex-tile now"><span class="ex-tl">F at your cutoff</span><span class="ex-tv" id="f1-f"></span>
<span class="ex-ts">the balance of precision and recall</span></div>
<div class="ex-tile best"><span class="ex-tl">○ Highest F (Fmax)</span><span class="ex-tv" id="f1-fmax"></span>
<span class="ex-ts">at any cutoff in <span class="v" id="f1-best"></span>; it does not move with the slider</span></div>
</div>
<div class="ex-box" id="f1-track"></div>
<div class="ex-box" id="f1-curve"></div>
</figure>
<details class="prose ex-more"><summary>How the leaderboard does this over many proteins</summary>
<p>The leaderboard has many proteins, not one. At each cutoff it works out precision and recall
for each protein, then averages them over proteins; F comes from the two averages. This is the
protein-by-protein Fmax of the CAFA function-prediction challenge. Precision is averaged over the
proteins with at least one call kept; recall over every protein with a true annotation. The
<b>true instances</b> (n) on the leaderboard are those true annotations, the denominator of
recall. The leaderboard tries 101 cutoffs, evenly spaced through the tool's own scores; here
every whole-number cutoff from 0 to 100 is tried.</p>
</details>

<h2 id="auprc">AUPRC: every cutoff at once</h2>
<div class="prose">
<p>Fmax keeps one cutoff. <b>AUPRC</b>, the area under the precision-recall curve, looks at every
cutoff. Put every call in one list, best score first. Take the calls one at a time; after each,
write down the precision and recall so far. Each call that finds a new domain adds a strip of
area: its width is the recall gained and its height is the precision at that point.</p>
<p>\[\text{AUPRC} = \sum_k (R_k - R_{k-1})\,P_k\]</p>
<p>Here \(P_k\) and \(R_k\) are the precision and recall after the \(k\)-th call of the list.
A wrong call adds no area itself, but it lowers the precision, and so the height of every strip
after it. AUPRC runs from 0 to 1, and higher is better.</p>
</div>
<figure class="ex-fig" id="fig2">
<figcaption><span class="ex-made-up">made-up example</span><b>Figure 5.</b> The precision-recall curve
of protein A's calls, and what happens when protein B is added. <details class="capmore"><summary>How to read Figure 5</summary>Each point is one call, taken in
score order; its position is the precision and recall after taking it. The shaded strips add up to
the AUPRC. Lower the cutoff to add calls one by one, and switch protein B on to see Fmax and
AUPRC move in opposite directions.</details></figcaption>
<div class="ex-legend" aria-label="Key to Figure 5">
@@LEG2@@
</div>
<div class="ex-controls">
<label for="f2-cut"><span>Score cutoff: take calls scoring at least <span class="v mono" id="f2-t"></span></span>
<input type="range" id="f2-cut" min="0" max="100" step="1" value="0"></label>
<span class="chipgroup" id="f2-which" role="group" aria-label="Proteins in the list">
<button type="button" class="chip" data-b="0" aria-pressed="true">protein A only</button>
<button type="button" class="chip" data-b="1" aria-pressed="false">add protein B</button></span>
</div>
<div class="ex-box" id="f2-curve"></div>
<p class="ex-read">Area of the calls taken so far: <span class="v" id="f2-area"></span>. AUPRC, with every
call taken: <span class="v" id="f2-auprc"></span>. Fmax of the same proteins: <span class="v" id="f2-fmax"></span>.</p>
<div class="ex-scroll"><table class="ex-t" id="f2-table"><thead><tr><th>score</th><th data-col="a">protein A only</th><th data-col="ab">A and B</th></tr></thead>
<tbody><tr><td>Fmax</td><td class="mono" data-col="a" id="f2-a-only-fmax"></td><td class="mono" data-col="ab" id="f2-ab-fmax"></td></tr>
<tr><td>AUPRC</td><td class="mono" data-col="a" id="f2-a-only-auprc"></td><td class="mono" data-col="ab" id="f2-ab-auprc"></td></tr></tbody></table></div>
<p class="ex-read">The list behind the curve, best score first. Grey rows score below the cutoff.</p>
<div class="ex-scroll"><table class="ex-t" id="f2-list"><thead><tr><th>rank</th><th>protein</th><th>call</th><th></th>
<th>precision</th><th>recall</th><th>area added</th></tr></thead><tbody></tbody></table></div>
</figure>
<details class="prose ex-more"><summary>Why adding protein B moves Fmax up and AUPRC down</summary>
<p>Protein B has five Ig domains, and its five calls are all correct, but they score 45 to 60.
Fmax averages protein by protein, so protein B counts as one protein of two, whatever its number
of domains. On its own protein B is perfect, so Fmax goes up. AUPRC pools every call of every
protein into one list. Protein B's domains are five of the eight true domains. In the list its
calls come after one or two of protein A's wrong calls (scores 70 and 55), so AUPRC goes down.
Use Fmax when
you will keep every call above one cutoff. Use AUPRC when you will rank calls and read down the
list.</p>
</details>

<h2 id="iou">Median IoU: are the ends in the right place?</h2>
<div class="prose">
<p><b>IoU</b> (intersection over union) is the number of residues the call and the true domain
share, divided by the number of residues covered by either. It is 1 when the call starts and ends
where the domain does, and 0 when they do not overlap. A call needs an IoU of 0.5 or more to be correct.</p>
<p>\[\text{IoU} = \frac{|\text{call} \cap \text{true domain}|}{|\text{call} \cup \text{true domain}|}\]</p>
</div>
<figure class="ex-fig" id="fig3">
<figcaption><span class="ex-made-up">made-up example</span><b>Figure 6.</b> IoU of one call with one true
domain. <details class="capmore"><summary>How to read Figure 6</summary>Top: a 200-residue protein with one true domain, and the call below it; the brackets
underneath show the shared residues and the residues covered by either. It starts at the example on
the Methods page (call 30–129, domain 10–109). Drag the call, or its handles, to see IoU change. Bottom: the IoU
of each correct call of protein A in Figure 4, with your call added when it is correct; the dashed
line is their median.</details></figcaption>
<div class="ex-legend" aria-label="Key to Figure 6">
@@LEG3@@
</div>
<p class="ex-hint">Drag the black call to move it, or drag its handles to move one end.</p>
<div class="ex-box ex-drag" id="f3-track"></div>
<div class="ex-tiles" aria-live="polite">
<div class="ex-tile"><span class="ex-tl">Shared residues</span><span class="ex-tv" id="f3-inter"></span>
<span class="ex-ts">in both the call and the true domain</span></div>
<div class="ex-tile"><span class="ex-tl">Covered by either</span><span class="ex-tv" id="f3-union"></span>
<span class="ex-ts">in the call, the true domain, or both</span></div>
<div class="ex-tile now"><span class="ex-tl">IoU of your call</span><span class="ex-tv" id="f3-iou"></span>
<span class="ex-ts">shared ÷ covered by either: <span id="f3-verdict"></span></span></div>
<div class="ex-tile best"><span class="ex-tl">Median IoU</span><span class="ex-tv" id="f3-median"></span>
<span class="ex-ts">the middle of the <span class="v" id="f3-n"></span> correct calls below</span></div>
</div>
<div class="ex-controls ex-exact">
<label for="f3-start"><span>Call starts at residue <span class="v mono" id="f3-start-v"></span></span>
<input type="range" id="f3-start" min="1" max="200" step="1" value="@@S@@"></label>
<label for="f3-end"><span>Call ends at residue <span class="v mono" id="f3-end-v"></span></span>
<input type="range" id="f3-end" min="1" max="200" step="1" value="@@E@@"></label>
</div>
<div class="ex-box" id="f3-strip"></div>
<p class="ex-read"><span id="f3-mine"></span></p>
</figure>
<details class="prose ex-more"><summary>Median IoU on the leaderboard</summary>
<p><b>Median IoU</b> on the leaderboard is the middle IoU of all of a tool's correct calls. Half of
the correct calls match their domain at least that well. Since a correct call has an IoU of at least
0.5, the median runs from 0.5 to 1. Single-residue annotations, such as an active site, are left
out: an IoU against one residue says nothing about where the ends are.</p>
</details>

<h2 id="dedup">Raw or dedup: one domain, many calls</h2>
<div class="prose">
<p>A tool often finds the same domain through several proteins of the relative, and reports one
call for each. <b>Raw</b> keeps every call: the first copy can be correct, and every other copy
counts as wrong. <b>Dedup</b> merges calls of the same family on the same protein that overlap each
other with an IoU of 0.5 or more, keeping the highest-scoring one. Two copies of a domain side by
side barely overlap, so both are kept.</p>
</div>
<figure class="ex-fig" id="fig4">
<figcaption><span class="ex-made-up">made-up example</span><b>Figure 7.</b> Protein A's seven calls, raw
and after dedup. <details class="capmore"><summary>How to read Figure 7</summary>Switch between the two: dedup merges the two lower-scoring PH calls into the PH
call scoring 95, and the table shows how the scores change.</details></figcaption>
<div class="ex-legend" aria-label="Key to Figure 7">
@@LEG4@@
</div>
<div class="ex-controls">
<span class="chipgroup" id="f4-which" role="group" aria-label="Raw or dedup">
<button type="button" class="chip" data-mode="raw" aria-pressed="true">raw</button>
<button type="button" class="chip" data-mode="dedup" aria-pressed="false">dedup</button></span>
</div>
<div class="ex-box" id="f4-track"></div>
<div class="ex-scroll"><table class="ex-t" id="f4-table"><thead><tr><th>score</th><th data-col="raw">raw</th><th data-col="dedup">dedup</th></tr></thead>
<tbody><tr><td>calls</td><td class="mono" data-col="raw" id="f4-raw-n"></td><td class="mono" data-col="dedup" id="f4-dedup-n"></td></tr>
<tr><td>precision, every call kept</td><td class="mono" data-col="raw" id="f4-raw-p0"></td><td class="mono" data-col="dedup" id="f4-dedup-p0"></td></tr>
<tr><td>Fmax</td><td class="mono" data-col="raw" id="f4-raw-fmax"></td><td class="mono" data-col="dedup" id="f4-dedup-fmax"></td></tr>
<tr><td>AUPRC</td><td class="mono" data-col="raw" id="f4-raw-auprc"></td><td class="mono" data-col="dedup" id="f4-dedup-auprc"></td></tr></tbody></table></div>
</figure>
<details class="prose ex-more"><summary>When dedup raises a score, and when it lowers one</summary>
<p>Here both merged calls were wrong copies, so recall does not change, and precision, Fmax and
AUPRC go up. Dedup can also lower a score: when the higher-scoring call misses the domain's ends
and a lower-scoring copy matches them, dedup keeps the one that misses. Comparing raw with dedup
separates finding a domain from reporting it many times.</p>
</details>

<h2 id="cost">Cost: core-hours, GPU-hours and the price of an hour</h2>
<div class="prose">
<p><b>Core-hours</b> are the cores a search reserved multiplied by its wall time, so a task that sat
partly idle still counts all its cores. They come from the run's own task records on Stanford's
Sherlock cluster, so they are marked <span class="prov measured">measured</span>. Numbers a tool's
submitter gives, on hardware they name, would be marked <span class="prov reported">reported</span>
(CPU-h reported); none have been submitted yet. The leaderboard divides the search's core-hours by
the number of relatives searched and scales them to 1,000 human proteins (queries). <b>GPU-hours</b>
are the same for GPU time; no search here used a GPU. <b>Peak RAM</b> is the largest memory any of
the search's tasks held, in GB; it is not priced.</p>
<p>The leaderboard shows estimated cost per 50k proteins (20k protein-coding genes, 2.5 isoforms/gene).
It multiplies the per-1,000-query example below by 50, assuming search time scales linearly with query count.</p>
<p>The example puts a price on each hour:</p>
<p>\[\begin{aligned}\text{cost\_usd\_est} &= \text{core-hours} \times r_\text{cpu}\\ &+ \text{GPU-hours} \times r_\text{gpu}\end{aligned}\]</p>
<p>per 1,000 queries, where \(r_\text{cpu}\) is the price of one CPU-hour and \(r_\text{gpu}\) of one
GPU-hour, in US dollars. A core-hour is priced as one CPU-hour.</p>
</div>
<figure class="ex-fig" id="fig5">
<figcaption><b>Figure 8.</b> The cost formula with your own numbers. <details class="capmore"><summary>How to read Figure 8</summary>It starts at phmmer's measured
core-hours per 1,000 queries against zebrafish (from Table 1) and the site's default prices. These
are AWS on-demand rates for a c7i.large CPU (half its 2-vCPU hourly price) and a g5.xlarge GPU. Drag any underlined
number to see the cost change.</details></figcaption>
<p class="ex-hint">Drag any <span class="scrub-demo">underlined number</span> left or right to change it
(hold Shift for small steps), or click it and use the arrow keys.</p>
<p class="ex-formula">cost per 1,000 queries =
<span class="scrub" data-for="f5-cpu" data-step="0.005" data-name="core-hours per 1,000 queries"></span> core-hours
× $<span class="scrub" data-for="f5-rcpu" data-step="0.0005" data-name="price per CPU-hour"></span> per CPU-hour
+ <span class="scrub" data-for="f5-gpu" data-step="0.01" data-name="GPU-hours per 1,000 queries"></span> GPU-hours
× $<span class="scrub" data-for="f5-rgpu" data-step="0.01" data-name="price per GPU-hour"></span> per GPU-hour</p>
<div class="ex-tiles" aria-live="polite">
<div class="ex-tile"><span class="ex-tl">CPU part</span><span class="ex-tv" id="f5-a"></span>
<span class="ex-ts">core-hours × price per CPU-hour</span></div>
<div class="ex-tile"><span class="ex-tl">GPU part</span><span class="ex-tv" id="f5-b"></span>
<span class="ex-ts">GPU-hours × price per GPU-hour</span></div>
<div class="ex-tile best"><span class="ex-tl">Estimated cost</span><span class="ex-tv" id="f5-out"></span>
<span class="ex-ts">US dollars per 1,000 queries</span></div>
</div>
<details class="ex-exact"><summary>Type exact numbers</summary>
<div class="ex-controls">
<label for="f5-cpu">core-hours per 1,000 queries <input type="number" id="f5-cpu" min="0" step="any" inputmode="decimal" value="@@CPU@@"></label>
<label for="f5-gpu">GPU-hours per 1,000 queries <input type="number" id="f5-gpu" min="0" step="any" inputmode="decimal" value="0"></label>
<label for="f5-rcpu">r_cpu, USD per CPU-hour <input type="number" id="f5-rcpu" min="0" step="any" inputmode="decimal" value="@@RCPU@@"></label>
<label for="f5-rgpu">r_gpu, USD per GPU-hour <input type="number" id="f5-rgpu" min="0" step="any" inputmode="decimal" value="@@RGPU@@"></label>
</div></details>
</figure>
<p class="prose muted">The made-up example is also in this page's JSON copy. Definitions of every
score as the benchmark computes them, with a worked example from the real data, are on
<a href="methods.html">Methods</a>.</p>
<script type="application/json" id="toy-data">@@TOY@@</script>
<script defer src="assets/explainers.js"></script>
<link rel="stylesheet" href="assets/katex/katex.min.css">
<script defer src="assets/katex/katex.min.js"></script>
<script defer src="assets/katex/contrib/auto-render.min.js"
 onload="renderMathInElement(document.body,{delimiters:[{left:'\\[',right:'\\]',display:true},{left:'\\(',right:'\\)',display:false}]})"></script>
"""
    leg1 = "".join([li("true", "true domain on the protein line"), li("kept", "call kept at this cutoff"),
                    li("drop", "call below the cutoff: not counted"), glyphs, li("line", "F at each cutoff"),
                    li("cut", "your cutoff"), li("ring", "highest F (Fmax)")])
    leg2 = "".join([li("dot", "call taken: precision and recall after it"), li("dot-off", "call below the cutoff"),
                    li("area", "area of the calls taken"), li("area-off", "area the lower-scoring calls would add")])
    leg3 = "".join([li("true", "true domain"), li("kept", "the call you set"),
                    li("bracket", "shared residues, and residues covered by either"),
                    li("dot", "IoU of a correct call of protein A"), li("your", "IoU of your call"),
                    li("median", "median")])
    leg4 = "".join([li("true", "true domain"), li("kept", "call that counts"),
                    li("drop", "call merged into a higher-scoring one: not counted"), glyphs])
    for k, v in {"@@LEG1@@": leg1, "@@LEG2@@": leg2, "@@LEG3@@": leg3, "@@LEG4@@": leg4,
                 "@@S@@": str(TOY["iou"]["call"]["start"]), "@@E@@": str(TOY["iou"]["call"]["end"]),
                 "@@CPU@@": f"{per1k:.4f}", "@@RCPU@@": f"{R_CPU:.6g}", "@@RGPU@@": f"{R_GPU}",
                 "@@TOY@@": toy_json}.items():
        body = body.replace(k, v)
    return layout("How the scores work", "explainers", body, src,
                  description="Fmax, AUPRC, median IoU, raw against dedup and the cost formula, each worked "
                              "through on a made-up protein you can change.")


def page_claims_schema(src: dict, cards: list[dict], inv: dict) -> str:
    example = (ROOT_DIR / "claims" / "kmerseek.yaml").read_text().split("claims:\n", 1)[1].split("\n\n  - id:", 1)[0]
    badges = "".join(f'<p><img src="badges/claims-{c["tool"]}.svg" alt="claims for {esc(c["tool"])}: '
                     f'{c["counts"]["alive"]} alive, {c["counts"]["retired"]} retired, {c["counts"]["untested"]} untested"></p>'
                     f'<pre><code>![claims](https://seanome.github.io/protein-function-annotation-leaderboard/badges/claims-{c["tool"]}.svg)</code></pre>'
                     for c in cards)
    body = f"""<h1>claims.yaml</h1>
<div class="prose">
<p>One file per tool, <span class="mono">claims/&lt;tool&gt;.yaml</span>, lists the tool's claims. Each claim
has the claim in plain words, the result that would retire it (<b>kill</b>), the data it is tested on
(<b>scope</b>), and a <b>test</b>. The file never states a verdict. <span class="mono">scripts/claims.py</span>
runs each test and sets the status:</p>
<ul>
<li><b>table</b>, <b>table_bins</b>, <b>table_max</b>, <b>table_count_passing</b>: recomputed from
<span class="mono">results.parquet</span> on every build.</li>
<li><b>record</b>, <b>record_compare</b>: a number quoted from the experiment inventory
(<span class="mono">data/experiments.json</span>, copied from {esc(inv['repo'])} at commit
<a class="mono" href="https://github.com/{esc(inv['repo'])}/blob/{esc(inv['commit'])}/{esc(inv['path'])}">{esc(inv['commit'][:8])}</a>,
PR {inv['pr']}; recorded in <span class="mono">data/experiments.SOURCE.json</span>). The quote must
match the recorded value character for character, so a notebook that changes a number fails the check until the claim
is updated.</li>
<li><b>not_run</b>: no test yet; the claim is untested and the reason is shown.</li>
</ul>
<p>A test may carry a <b>verdict</b>: the wording of its verdict line, with the resolved numbers
filled in. Without one, the line is the test's own result.</p>
<p>A claim about another group's tool carries <b>author_claim</b>: the authors' own words, under 15,
with the link to their paper, README or website. <span class="mono">scripts/fetch_quote.py</span> fetches
the page, refuses a quote that is not on it, and records the quote's sha256. The build fails when a
quote no longer matches that sha256, so a quote cannot be edited by hand. A <b>table</b> test may also
carry <b>min_instances</b> (a relative with fewer truth regions in the stratum is left out and named)
and a one-sided kill, <b>below_by_more_than</b>, where only a shortfall against the other tool counts.</p>
<p>A claim retired by a record test is dated with the date of that inventory record. A claim retired
by a table test has no date, because the tables are recomputed on every build and the build cannot
tell when the claim was first disproved. The "last disproved" date on a card counts only dated
results.</p>
<p>The full schema: <a class="mono" href="claims/schema.json">claims/schema.json</a>. The first claim of
<a class="mono" href="claims/kmerseek.yaml">claims/kmerseek.yaml</a>:</p>
<pre><code>{esc(example)}</code></pre>
<h2 id="badge">Badge and CI check</h2>
<p>Every push and pull request runs <span class="mono">python scripts/claims.py --check</span> in a GitHub
Action (<a class="mono" href="https://github.com/{REPO}/blob/main/.github/workflows/claims.yml">.github/workflows/claims.yml</a>).
It fails when a file breaks the schema, a quote no longer matches its record, or a table test cannot
find its rows. A second job rebuilds the site from <span class="mono">data/</span> and fails if any
page differs from the committed one. The build also writes a badge per tool from the same verdicts:</p>
{badges}
</div>"""
    return layout("claims.yaml", "claims", body, src, description="The claims.yaml format, the CI check and the badge.")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", type=Path, default=Path("data"))
    ap.add_argument("--out", type=Path, default=Path("docs"))
    ap.add_argument("--why", type=Path, default=ROOT_DIR / "results/why",
                    help="the why-page numbers (Prompt E); a missing file shows as not yet measured")
    a = ap.parse_args()
    global DATA_DIR
    DATA_DIR = a.data
    res, comp, src, prov, cov = load(a.data)
    global KMER_PICK
    KMER_PICK = kmerseek_pick(res)
    global WEAK
    WEAK = load_weak(a.data, src)

    unknown = set(res["tool"].unique()) - set(TOOLS)
    if unknown:
        raise SystemExit(f"tools with no card facts: {unknown}")
    species_mya = {r["species"]: r["species_mya"] for r in
                   res.select("species", "species_mya").unique().iter_rows(named=True)
                   if r["species_mya"] is not None and not math.isnan(r["species_mya"])}
    global SPECIES_MYA, DEFAULT_WORDS
    SPECIES_MYA = species_mya
    DEFAULT_WORDS = (f"Pfam truth set, raw calls, zebrafish ({mya_label(species_mya['zebrafish'])} Mya) "
                     "as the relative searched")
    tools_used = set(res["tool"].unique())
    base, base_comp = load_baselines(a.data, res)
    rows = row_order(res)
    base_used = set() if base is None else set(base["tool"].unique())
    if base is not None:
        # Pinned under the search tools: their order continues after the last search row.
        for p in sorted(base.select("tool", "setting").unique().iter_rows(named=True),
                        key=lambda q: (list(BASELINES).index(q["tool"]), q["setting"])):
            rows.append(dict(p, order=len(rows), label=BASELINE_SETTING.get(p["setting"], p["setting"]),
                             words=BASELINE_SETTING.get(p["setting"], p["setting"]), shape="circle"))
    searched = sorted({f'{r["tool"]}|{r["setting"]}|{r["species"]}'
                       for f in ([res] if base is None else [res, base.filter(pl.col("applicable"))])
                       for r in f.select("tool", "setting", "species").unique().iter_rows(named=True)})
    meta = {
        "geneGroups": json.loads((a.data / "gene_groups/summary.json").read_text())
                      if (a.data / "gene_groups/summary.json").exists() else None,
        "defaults": DEFAULTS,
        "chiprows": mark_empty(chiprows(species_mya), res),
        "rows": rows,
        "tools": {t: {"name": TOOLS[t]["name"], "kind": TOOLS[t]["kind"], "shape": TOOLS[t]["shape"],
                      "tags": [w for k, w in (("3D structure prediction", "needs 3D structure prediction"), ("GPU", "needs GPU"))
                               if TOOLS[t]["needs"][k]]}
                  for t in sorted(tools_used)}
        | {t: {"name": BASELINES[t]["name"], "kind": "nosearch", "shape": "circle", "tags": []}
           for t in sorted(base_used)},
        "kinds": KINDS,
        "species": {s: {"name": SPECIES[s], "mya": mya_label(species_mya[s]) if s in species_mya else None}
                    for s in SPECIES},
        "truthNames": TRUTH,
        "metrics": METRICS,
        "axes": AXES,
        "scaling": SCALING,
        "searched": searched,
        "source": src,
        # Weak hits right: tool -> species -> {k, n, lo, hi, ...}, dark proteins, E 1-10, test half
        "weak": weak_json(),
        "weakSpecies": [{"id": s, "name": n} for s, n in WEAK_SPECIES],
        # "?" buttons with their definitions, drawn by app.js into Table 1's header and the
        # filter rows (terms.js shows them).
        "terms": {"th": {t: term_btn(t, "th") for t in TERMS}, "short": {t: PLAIN[t][0] for t in PLAIN}, "filters": {"calls": term_btn("calls", "filters")},
                  "axes": {a["id"]: term_btn(a["id"], "ax") for a in AXES if a["id"] in TERMS}},
    }
    full = {"meta": meta, "results": results_json(res, base), "compute": compute_json(comp, base_comp)}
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
    gpu_tools = set(comp.filter((pl.col("gpu_h_per_1000_queries") > 0) | (pl.col("db_gpu_h") > 0))["tool"].unique())
    tested_mya = dict(real.select("species", "species_mya").unique().iter_rows())
    tested = diagram_tested(n_q, tools_used, n_settings, tested_mya, n_relatives, truth_sets, gpu_tools)
    has_pileup = (a.data / "pileup/regions.parquet").exists()
    pf = pileup_figures_html(a.data) if has_pileup else {}
    bh = best_hit.values(a.data)
    if bh is not None:
        best_hit.copy_figures(a.data, out)
    (out / "leaderboard.html").write_text(page_leaderboard(payload, src, n_q, tools_used | base_used, dd, tested,
                                                     leaderboard_figures(res, pf.get("upset", "")),
                                                     best_hit.section(bh, src)))
    (out / "index.html").write_text((out / "leaderboard.html").read_text())
    if pf:
        (out / "data" / "upset.json").write_text(json.dumps(pf["upset_json"], separators=(",", ":")))
        (out / "proteins.html").write_text(page_proteins(src, pf["map"]))
    else:
        for stale in ("proteins.html", "proteins.html.json", "data/upset.json"):
            (out / stale).unlink(missing_ok=True)
    (out / "cost.html").write_text(page_cost(payload, src, n_q, tools_used | base_used))
    (out / "coverage.html").write_text(page_coverage(cov, src, species_mya))
    (out / "methods.html").write_text(page_methods(res, comp, src, prov, pf.get("gallery", ""), base))
    (out / "explainers.html").write_text(page_explainers(src, comp))
    s40 = None
    if (a.data / "scope40_summary.json").exists():
        body40, s40 = scope40_page.page(a.data, R_CPU, R_GPU)
        (out / "scope40.html").write_text(layout(
            "SCOPe40 ranking", "scope40", body40, src,
            description="Does each tool rank a SCOPe domain's relatives above the first unrelated hit?"))
        (out / "data" / "scope40.json").write_text(json.dumps(s40, separators=(",", ":"), allow_nan=False))
    import claims as claims_mod
    schema = json.loads((ROOT_DIR / "claims/schema.json").read_text())
    resolver = claims_mod.Resolver(a.data)
    cards = []
    (out / "claims").mkdir(parents=True, exist_ok=True)
    for f in sorted((ROOT_DIR / "claims").glob("*.yaml")):
        cl = claims_mod.resolve_file(f, resolver, schema)
        cards.append(cl)
        (out / "claims" / f.name).write_text(f.read_text())
        (out / "data/claims").mkdir(parents=True, exist_ok=True)
        (out / f"data/claims/{cl['tool']}.json").write_text(json.dumps(cl, indent=1, ensure_ascii=False) + "\n")
        (out / "badges").mkdir(parents=True, exist_ok=True)
        (out / f"badges/claims-{cl['tool']}.svg").write_text(claims_mod.badge(cl["tool"], cl["counts"]))
    (out / "claims" / "schema.json").write_text((ROOT_DIR / "claims/schema.json").read_text())
    claims_by_tool = {c["tool"]: c for c in cards}
    (out / "claims.html").write_text(page_claims(src, cards))
    import failure_modes as fm_mod
    fm = fm_mod.site_json(fm_mod.load(), REPO, {t: TOOLS[t]["name"] for t in tools_used})
    (out / "data" / "failure_modes.json").write_text(json.dumps(fm, indent=1, ensure_ascii=False) + "\n")
    (out / "failure_modes").mkdir(parents=True, exist_ok=True)
    for stale in (out / "failure_modes").glob("*"):  # drop copies whose source was removed
        stale.unlink()
    for f in sorted((ROOT_DIR / "failure_modes").glob("*")):
        (out / "failure_modes" / f.name).write_text(f.read_text())
    (out / "failure-modes.html").write_text(page_failure_modes(src, fm))
    (out / "tools" / "index.html").write_text(page_tools_index(src, tools_used, res, comp, claims_by_tool, fm))
    (out / "claims-schema.html").write_text(page_claims_schema(src, cards, resolver.inv_src))
    import contribute_pages
    contribute_pages.write(out, src, layout)
    import known_cases_page
    kc_comp = compute_json(comp)
    kc_cost = {}
    for t in sorted(tools_used):
        best = card_numbers(t, res, comp)["best_setting"]
        sp = "all" if t == "hmmscan" else "zebrafish"
        kc_cost[t] = dict(kc_comp.get(f"{t}|{best}|{sp}", {}))
        # compute_json carries no GPU hours for a database build. The known cases page names
        # ProstT5's, because every query there needs its shape letters predicted on a GPU.
        row = comp.filter((pl.col("tool") == t) & (pl.col("setting") == best)
                          & (pl.col("species") == sp))
        if row.height and row["db_gpu_h"][0] and row["db_n"][0]:
            kc_cost[t]["db_gpu_h_per_db"] = row["db_gpu_h"][0] / row["db_n"][0]
            kc_cost[t]["db_n"] = row["db_n"][0]
    kc_cost["r_cpu"], kc_cost["r_gpu"] = R_CPU, R_GPU
    known_cases_page.page(layout, src, a.data, TOOLS, KINDS, kc_cost, setting_words, out)
    for t in sorted(tools_used):
        nums = card_numbers(t, res, comp)
        nums["compares"] = compares_words(t, res)
        md = card_markdown(t, nums, src, fm["entries"])
        (out / "tools" / f"{t}.md").write_text(md[0] + "\n" + md[1])
        card = {
            "tool": t, "name": TOOLS[t]["name"], "kind": KINDS[TOOLS[t]["kind"]]["label"],
            "compares": nums["compares"], "needs": TOOLS[t]["needs"],
            "reference": TOOLS[t]["reference"], "score": TOOLS[t]["score"],
            "caveats": TOOLS[t]["caveats"], "version": TOOLS[t]["version"],
            "known_failure_modes": [r for r in fm["entries"] if t in r["shown_on_cards"]],
            "licence": TOOLS[t]["licence"], "commercial_use": TOOLS[t]["commercial"],
            "licence_url": TOOLS[t]["licence_url"],
            "container": TOOLS[t]["container"], "command": TOOLS[t]["command"],
            "numbers_from": {"repo": src["repo"], "commit": src["commit"],
                             "filters": "pfam, raw, " + nums["species"]},
            "best_setting": nums.get("best_setting"),
            "strong": nums.get("strong", []), "weak": nums.get("weak", []),
            "cost_per_1000_queries": None if not nums.get("cost_here") else {
                "core_h_reserved_per_relative": nums["cost_here"]["cpu_h_per_1000_queries"],
                "n_relatives": nums["cost_here"]["n_relatives"],
                "database_build_core_h": nums["cost_here"]["db_cpu_h"],
                "database_build_gpu_h": nums["cost_here"]["db_gpu_h"],
                "peak_rss_gb": nums["cost_here"]["peak_rss_gb"],
                "hardware": nums["cost_here"]["hardware"]},
            "hardware": {
                "search": hardware_summary(HW, t, nums.get("best_setting"), build=False),
                "database_build": hardware_summary(HW, t, nums.get("best_setting"), build=True),
                "source": HW_PROV,
            },
            "questions": [re.sub(r"\*\*", "", q[3:]) for q in questions(t, nums)],
            "markdown": f"{t}.md",
        }
        (out / "tools" / f"{t}.json").write_text(json.dumps(card, indent=1, allow_nan=False) + "\n")
        (out / "tools" / f"{t}.html").write_text(page_card(t, md, src, card_figure(t, nums, res) + card_pr_figure(t, nums, res),
                                                         claims_by_tool.get(t), fm["entries"]))
    (out / "data" / "SOURCE.json").write_text(json.dumps(src, indent=1) + "\n")
    if (a.data / "pileup/regions.parquet").exists():
        # The page credits its tables to this commit; without it, the copy is of unknown origin.
        if not src.get("pileup_commit"):
            raise SystemExit("data/pileup/ exists but data/SOURCE.json has no pileup_commit; "
                             "re-run `make tables` so the pile-up tables are credited to their commit")
        import pileup
        calls = pl.read_parquet(a.data / "pileup/calls.parquet").select("tool", "setting").unique()
        kinds = list(KINDS)
        panels = sorted(({"tool": t, "setting": st, "kind": TOOLS[t]["kind"]} for t, st in calls.iter_rows()),
                        key=lambda q: (kinds.index(q["kind"]), list(TOOLS).index(q["tool"]),
                                       setting_key(q["tool"], q["setting"])))
        data, check = pileup.build(a.data, panels)
        (out / "data" / "pileup.json").write_text(json.dumps(data, separators=(",", ":"), allow_nan=False))
        (out / "data" / "pileup_check.json").write_text(json.dumps(check, indent=1) + "\n")
        prov["pileup"] = json.loads((a.data / "pileup/provenance.json").read_text())
        (out / "pileup.html").write_text(page_pileup(src, res, prov, data, check, pileup.readouts(data)))
    else:
        # No pile-up tables in data/: remove the pages an earlier build wrote from older ones.
        for stale in ("pileup.html", "pileup.html.json", "data/pileup.json", "data/pileup_check.json"):
            (out / stale).unlink(missing_ok=True)

    if (a.data / "alphabets/classes.parquet").exists():
        # The alphabet page's tables come from their own commit (data/SOURCE.json alphabets_commit).
        if not src.get("alphabets_commit"):
            raise SystemExit("data/alphabets/ exists but data/SOURCE.json has no alphabets_commit; "
                             "run `make alphabet-tables`")
        import alphabets
        al_src = {"repo": src["repo"], "commit": src["alphabets_commit"], "commit_date": src["alphabets_commit_date"],
                  "path": "results/leaderboard/alphabets",
                  "copied_at": src.get("alphabets_copied_at") or src["copied_at"]}
        al_body, al_data = alphabets.build(alphabets.load(a.data), al_src)
        (out / "alphabets.html").write_text(layout(
            "Reduced alphabets", "alphabets", al_body, al_src,
            head='<script defer src="assets/alphabets.js"></script>',
            description="Evidence per aligned position, kappa and usable seed lengths for the 19 kmerseek alphabets."))
    else:
        al_src = al_data = None
        for stale in ("alphabets.html", "alphabets.html.json"):
            (out / stale).unlink(missing_ok=True)
    # The "Why this project" page, from results/why/ (Prompt E) and data/why/.
    import why_page
    wy = why_page.Why(a.why, a.data)
    why_body, why_data, why_map = why_page.page(wy, res, TOOLS, len(tools_used))
    (out / "why.html").write_text(layout(
        "Why this project", "why", why_body, src, head='<script defer src="assets/why.js"></script>',
        description="Why ocean animal proteins need measuring, in four screens: the gap, why it exists, "
                    "what funding buys, who is behind it."))
    if why_map:
        (out / "data" / "why_map.json").write_text(json.dumps(why_map, separators=(",", ":")))
    else:
        (out / "data" / "why_map.json").unlink(missing_ok=True)

    import gene_groups_page
    gene_groups_page.build(a.data, out, layout, src)
    gene_groups_page.build_detail_pages(a.data, out, layout, src, page_json)
    page_json(out, "gene-groups.html", src, json.loads((a.data / "gene_groups/summary.json").read_text()))

    # Every page also as JSON at its path plus .json.
    page_json(out, "leaderboard.html", src, {"note": "The table is drawn from these rows: results keyed "
              "truth|calls|species|stratum_axis|stratum, then tool|setting -> [fmax, auprc, median_iou_tp, "
              "n_truth_instances, n_tp_calls]; compute keyed tool|setting|species.", **full,
              "prices": {"r_cpu": R_CPU, "r_gpu": R_GPU, "source": PRICE_PAGE, "price_file": PRICE_FILE}})
    page_json(out, "index.html", src, {"note": "The table is drawn from these rows: results keyed "
              "truth|calls|species|stratum_axis|stratum, then tool|setting -> [fmax, auprc, median_iou_tp, "
              "n_truth_instances, n_tp_calls]; compute keyed tool|setting|species.", **full,
              "prices": {"r_cpu": R_CPU, "r_gpu": R_GPU, "source": PRICE_PAGE, "price_file": PRICE_FILE}})
    page_json(out, "cost.html", src, {"note": "Same rows as leaderboard.html.json. Figure 1 plots any two of "
              "the columns in 'axes' for every tool and setting that has both: scores from results "
              "[fmax, auprc, median_iou_tp], cpu = cpu_h_per_1000 * n / 1000, cost = (cpu_h_per_1000 * r_cpu + "
              "gpu_h_per_1000 * r_gpu) * n / 1000, wall = wall_h_per_1000 * n / 1000, ram = peak_rss_gb, "
              "db = db_cpu_h_per_db. A marker is filled when its cost is at most the budget. 'calculator' "
              "holds the calculator's inputs and outputs at the default inputs.",
              "axes": AXES, "prices": {"r_cpu": R_CPU, "r_gpu": R_GPU, "source": PRICE_FILE,
                                        "published": "2026-10-12", "read": "2026-10-15"},
              "calculator": calculator(full["results"], full["compute"], full["meta"]["rows"], DEFAULTS),
              "results": full["results"],
              "compute": full["compute"], "rows": full["meta"]["rows"]})
    page_json(out, "coverage.html", src, {"tables": [
        {"columns": h[1:], "rows": [{"tool": r[0], "instances": {c: (int(v.replace(",", "")) if v else None)
                                                             for c, v in zip(h[1:], r[1:])}} for r in rows]}
        for h, rows in parse_tables(cov)[:2]]})
    if (a.data / "inventory.md").exists():
        (out / "data" / "inventory.md").write_text((a.data / "inventory.md").read_text())
    else:
        (out / "data" / "inventory.md").unlink(missing_ok=True)
    page_json(out, "contribute/index.html", src, {
        "submission_guide": "https://github.com/seanome/protein-function-annotation-leaderboard/blob/main/CONTRIBUTING.md", "tested_region_form": "truth/index.html"})
    page_json(out, "contribute/truth/index.html", src, {
        "repository": contribute_pages.REPO, "issue_label": contribute_pages.ISSUE_LABEL,
        "experiment_types": contribute_pages.SHOWN})
    page_json(out, "known-cases.html", src,
              json.loads((out / "data/known_cases.json").read_text()))
    page_json(out, "methods.html", src, None)
    if s40 is not None:
        page_json(out, "scope40.html", src, s40["summary"])
    if pf:
        page_json(out, "proteins.html", src, {"note": "Figure 17 is drawn from data/pileup/ (regions.parquet, "
                                                   "calls.parquet); data/upset.json lists the regions behind each "
                                                   "column of Figure 15."})
    page_json(out, "why.html", src, {"note": "Numbers from results/why/ (see scripts/why_page.py); null means not yet measured. The proteome maps are data/why_map.json.", **why_data})
    page_json(out, "explainers.html", src, {"made_up_example": TOY, "terms": {
        k: {"name": n, "in_plain_words": PLAIN[k][1], "short": PLAIN[k][0], "explainer": h, "definition": w}
        for k, (n, h, w) in TERMS.items()}})
    page_json(out, "tools/index.html", src, {"cards": [f"{t}.json" for t in sorted(tools_used)]})
    page_json(out, "claims.html", src, {"claims": cards})
    page_json(out, "failure-modes.html", src, fm)
    page_json(out, "claims-schema.html", src, {"schema": json.loads((ROOT_DIR / "claims/schema.json").read_text())})
    if (out / "pileup.html").exists():
        page_json(out, "pileup.html", src, {
            "note": "Readouts computed by scripts/pileup.py readouts(), the same rules as the page's "
                    "readouts(); the matrix itself is data/pileup.json.",
            "matrix": "data/pileup.json", "per_residue_recall_check": check, **pileup.readouts(data)})
    for t in sorted(tools_used):
        page_json(out, f"tools/{t}.html", src, json.loads((out / "tools" / f"{t}.json").read_text()))
    # The organism pages: the home page and one page per pre-built species.
    if (a.data / "organism/lookups.jsonl").exists():
        sys.path.insert(0, str(ROOT_DIR / "scripts/organism"))
        import build as organism_build
        n_org = organism_build.build(a.data, out, sys.modules[__name__])
        print(f"organism pages: {n_org} pre-built species")
    else:
        raise SystemExit("data/organism/lookups.jsonl is missing: run scripts/organism/fetch.py and "
                         "lookups.py first (see the README), or the home page would not be written")
    if al_src:
        page_json(out, "alphabets.html", al_src, al_data)
    print(f"built {out}: {len(rows)} tool-setting rows, {len(tools_used)} cards, payload {len(payload) / 1e6:.2f} MB")


if __name__ == "__main__":
    main()
