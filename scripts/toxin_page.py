"""A separate toxin retrieval benchmark, built only from validated saved scores."""
import json
from build_toxin_scores import validate

LABELS = {
    'full_sequence': 'Whole-sequence Smith–Waterman',
    'framework_only': 'Cysteine framework only',
    'framework_then_rerank': 'Framework + loop slack 2, then sequence alignment',
    'cysteine_count_then_rerank': 'Same cysteine count, then sequence alignment',
    'loop_lengths_only': 'Loop lengths only',
    'loop_composition_only': 'Loop residue composition',
    'loop_anchored': 'Loop-by-loop sequence alignment',
}
ENDPOINTS = {'target':'Shared target or activity label', 'fold_connectivity':'Same measured disulfide connectivity',
             'fold_knottin':'Both labelled knottin', 'framework':'Same cysteine framework'}


def build(data, out, layout, source, page_json):
    report = validate(data/'toxins')
    frozen = json.loads((data/'toxins/validation.json').read_text())
    if report != frozen:
        raise ValueError('Toxin validation report differs from saved inputs')
    results = report['toxin_results']
    for row in results:
        method = row['method']
        if method.startswith('kmer_'):
            alphabet,k = method[5:].rsplit('_k',1)
            label = f'K-mer containment · {alphabet}, k = {k}'
        else:
            label = LABELS[method]
        row['label'] = label
    payload = {'results':results, 'cohorts':report['toxin_cohorts'], 'endpoints':ENDPOINTS}
    (out/'data/toxin_validation.json').write_text(json.dumps(frozen,indent=2)+'\n')
    source_url = f"https://github.com/{report['provenance']['source_repo']}/tree/{report['provenance']['source_commit']}/analysis/venom-retrieval"
    body = '''<nav class="group-breadcrumb" aria-label="Breadcrumb"><a href="leaderboard.html">All proteins</a> / <span aria-current="page">Toxins</span></nav>
<h1>Toxins</h1><p class="group-intro">Which methods retrieve peptides with the same known annotations as a toxin query?</p>
<dl class="group-facts"><div><dt>Retrieval methods and settings</dt><dd>17</dd></div><div><dt>Hits inspected per query</dt><dd>10</dd></div><div><dt>Peptides before exclusions</dt><dd>9,571</dd></div></dl>
<p>This saved pilot uses Swiss-Prot and ConoServer peptides, including non-toxin controls in the reference. Only toxin-labelled queries are scored here. These are retrieval scores, separate from the human Pfam domain scores.</p>
<section aria-labelledby="toxin-results-title"><h2 id="toxin-results-title">Retrieval from saved results</h2>
<div class="group-controls"><label>Shared annotation <select id="toxin-endpoint">''' + ''.join(f'<option value="{key}">{label}</option>' for key,label in ENDPOINTS.items()) + '''</select></label>
<label>Reference peptides <select id="toxin-reference"><option value="held_out_family">Exclude family and close sequences</option><option value="with_family">Keep family; exclude the query itself</option></select></label></div>
<p id="toxin-caption" aria-live="polite"></p><p>Click any column heading to sort. All three scores run from 0 to 1; higher is better.</p>
<div class="tablebox"><table id="toxin-results" data-sortable data-sort-column="1" data-sort-direction="descending"><thead><tr><th scope="col">Method and setting</th><th scope="col" data-sort-type="number">Precision at 10</th><th scope="col" data-sort-type="number">Recall at 10</th><th scope="col" data-sort-type="number">Candidate recall</th></tr></thead><tbody></tbody></table></div>
<details><summary>What the scores and annotation labels mean</summary>
<p>Precision at 10 is the number of matching annotations among the first ten hits, divided by ten, then averaged across queries. Returning fewer than ten hits does not shrink the denominator. Unlabelled hits earn no credit; missing labels do not establish inactivity.</p>
<p>Recall at 10 divides those matching hits by every matching annotation in that query’s reference. Candidate recall is the fraction of those matches that survived the method’s initial filter. No-hit queries score zero. Queries with no matching annotation anywhere in the reference are excluded and counted above the table.</p>
<p>The target comparison uses overlapping database target or activity labels, without translating between the two databases. It does not establish experimentally shared activity. Connectivity requires complete, experimentally measured disulfide bonds. Knottin is a curator’s fold label. Framework compares cysteine spacing; matching a framework does not establish a shared fold or target.</p>
<p>Exact duplicate sequences were collapsed before selecting queries. Family exclusion removes the query’s annotated family and sequences with a BLOSUM62 alignment-score ratio of at least 0.5. Some queries have no such neighbours. The labels come from the frozen pilot, not a fresh annotation download.</p>
<p>The k-mer rows compare complete k-mer sets in Python. They are not kmerseek binary searches: they have no index, region chaining or E-values. Smith–Waterman compares whole peptide sequences. These are descriptive pilot results, not a new search run.</p>
</details></section>
<section><h2>Saved results checked before reuse</h2>''' + f'''<p>{report['n_per_query_rows']:,} per-query records reproduced {report['n_original_values_checked']:,} original summary values across {report['n_combinations']} method, annotation and reference combinations. The toxin-only scores were then recomputed from those records. No searches were rerun.</p>
<p><a href="data/toxin_validation.json">Download scores, original-summary checks and input hashes</a> · <a href="{source_url}">Original pilot methods and data</a></p>''' + '''
<p>The older cys-frameworks run is excluded from this table: its kmerseek E-values were unfitted and its Poisson scores saturated. The completed December cys2 searches retain about 2 TB of raw hits, but have no validated per-query reductions in the audited output directories. They remain candidates for reuse. The separate ten-alphabet run was still running at the audit.</p>
<p>Saved phmmer and cysteine-spacing results also survive in the phylum benchmark. They use a different query set and measure toxin-labelled hits, so they are not pooled with this pilot.</p></section>
<section class="group-evidence"><h2>Why this is a separate toxin benchmark</h2><p>The 998 human queries on the main leaderboard contain no reviewed UniProt Toxin keyword entries. This page instead selects the saved pilot’s <span class="mono">is_toxin</span> query labels from Swiss-Prot and ConoServer. Its reference includes both toxins and controls.</p><p><a href="gene-groups.html">Gene-group membership and evidence</a> · <a href="leaderboard.html">Back to all proteins</a></p></section>'''
    body += '<script type="application/json" id="toxin-data">'+json.dumps(payload,allow_nan=False).replace('<','\\u003c')+'</script>'
    head = '<link rel="stylesheet" href="assets/gene-groups.css"><script defer src="assets/sortable-tables.js"></script><script defer src="assets/toxin-results.js"></script>'
    filename='gene-group-toxin.html'
    (out/filename).write_text(layout('Toxins','gene-group',body,source,head=head,description='Toxin retrieval scores recomputed from validated saved per-query results.'))
    page_json(out,filename,source,payload)
