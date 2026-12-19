"""Evidence and data availability for the gene-group filters."""
import csv
import html
import json
import hashlib
import math
from pathlib import Path


TOOL_LABELS = {
    'kmerseek_06_pilot': 'kmerseek 0.6.0-rc1 (pilot)',
    'mmseqs2_seqseq': 'MMseqs2', 'mmseqs2_iterative': 'MMseqs2, three rounds',
    'hmmer3_phmmer': 'phmmer', 'hmmer3_jackhmmer': 'jackhmmer',
    'hhblits': 'HH-suite (hhsearch)', 'foldseek': 'Foldseek',
    'prostt5': 'ProstT5 + Foldseek', 'reseek': 'reseek',
}
SPECIES_LABELS = {'zebrafish': 'Zebrafish', 'mouse': 'Mouse', 'chicken': 'Chicken',
                  'ciona': 'Ciona', 'fly': 'Fly', 'worm': 'Worm', 'yeast': 'Yeast',
                  'arabidopsis': 'Arabidopsis', 'ecoli': 'E. coli'}
UNSCORED_SPECIES = {'ptroglodytes': 'Chimpanzee', 'rnorvegicus': 'Rat', 'clupus': 'Dog',
                    'btaurus': 'Cow', 'mdomestica': 'Opossum', 'xtropicalis': 'Western clawed frog',
                    'all': 'Pfam models (no species)'}


def load_baselines(data):
    """Accept only results with matching frozen inputs and reproduced original metrics."""
    path = data / 'gene_groups/baseline_validation.json'
    if not path.exists():
        return None
    audit = json.loads(path.read_text())
    def check_hash(path, expected):
        if hashlib.sha256(path.read_bytes()).hexdigest() != expected:
            raise ValueError(f'Saved baseline validation has stale input: {path}')
    check_hash(data / 'gene_groups/membership.tsv', audit['membership_sha256'])
    check_hash(data / 'query_sets/human_midi_plus/truth/pfam/human_truth.parquet', audit['truth_sha256'])
    for name, expected in audit['scorer_sha256'].items():
        check_hash(data.parent / 'scorer' / name, expected)
    check_hash(data.parent / 'scripts/rescore_saved_gene_groups.py', audit['script_sha256'])
    if (audit['n_queries'], audit['n_group_queries'], audit['n_group_instances']) != (998,89,217):
        raise ValueError('Baseline cohort differs from the immune cohort')
    source_audit = json.loads((data / 'gene_groups/reuse_audit.json').read_text())
    expected_paths = {f['path'] for t in source_audit['tasks']
                      if t['status'] == 'COMPLETED' and t['exit'] == '0' for f in t['files']}
    reported_paths = [r['path'] for r in audit['validated'] + audit['rejected']]
    if set(reported_paths) != expected_paths or len(reported_paths) != len(expected_paths):
        raise ValueError('Incomplete or duplicated baseline validation report')
    seen = set()
    for r in audit['validated']:
        key = (r['tool'],r['setting'],r['species'],r['dedup_or_raw'])
        if key in seen or r['tool'] not in TOOL_LABELS or r['species'] not in SPECIES_LABELS:
            raise ValueError(f'Invalid or duplicate baseline identity: {key}')
        seen.add(key)
        if r['transfer_mode'] != 'projected' or r['interval_semantics'] != 'alignment' or r['dedup_or_raw'] not in ('raw','dedup'):
            raise ValueError('Incompatible baseline call rule')
        check_hash(data / f'query_sets/human_midi_plus/truth/pfam/maps/{r["species"]}.parquet', r['map_sha256'])
        for m in ('fmax','fmax_precision','fmax_recall','auprc','median_iou_tp'):
            a,b,c = r['reproduced'][m],r['original'][m],r['immune'][m]
            if not all(math.isfinite(v) for v in (a,b,c)) or abs(a-b)>1e-10 or not 0<=c<=1:
                raise ValueError(f'Unvalidated baseline score: {key} {m}')
    return audit


def build(data, out, layout, source):
    folder = data / 'gene_groups'
    summary = json.loads((folder / 'summary.json').read_text())
    groups = summary['groups']
    baseline = load_baselines(data)
    validated_n = len(baseline['validated']) if baseline else 0
    if baseline:
        (out / 'data/gene_groups_baseline_validation.json').write_text(json.dumps(baseline, indent=2)+'\n')
    rows = ''.join(f'<tr><td><a href="gene-group-{key}.html">{g["label"]}</a></td>'
                   f'<td>{g["n_queries"]}</td><td>{g["n_eligible"]}</td><td>{g["n_instances"]}</td></tr>'
                   for key, g in groups.items())
    members = list(csv.DictReader((folder / 'membership.tsv').open(), delimiter='\t'))
    entries = ''.join(f'<tr><td><a href="https://www.uniprot.org/uniprotkb/{r["accession"]}/entry">{r["accession"]}</a></td>'
                      f'<td>{html.escape(r["symbol"])}</td><td>{r["group"]}</td><td>{r["evidence"]}</td></tr>' for r in members)
    body = f'''<h1>Immune genes and toxins</h1>
<p class="lede">Compare domain-finding scores within a gene group. Membership comes from reference annotations, independently of the search tool.</p>
<p>Counts refer to the 998 human query proteins. A protein may belong to several groups.</p>
<div class="tablebox"><table><thead><tr><th>Group</th><th>Queries</th><th>Proteins with Pfam truth</th><th>Pfam domains</th></tr></thead><tbody>{rows}</tbody></table></div>
<h2>What the scores measure</h2>
<p>The immune view measures domain finding within immune proteins. It does not test whether a tool predicts immune function.</p>
<p>The dedicated immune page combines the December kmerseek 0.6.0-rc1 pilot with validated saved calls from the November baseline scoring run. Both copy target domains through the alignment. Raw and merged calls are kept separate.</p>
<p>{validated_n} baseline call tables reproduced {validated_n * 5} original metric values before immune scoring. The legacy leaderboard filter still contains only the pilot supplement.</p>
<p>All 16 complete pilot call tables survived. Recomputing the full query set reproduced all 80 published values before scoring the immune subset.</p>
<p>Every call on an eligible protein is retained, including false positives. Proteins with no hits remain in the recall denominator.</p>
<p>Fmax averages over proteins with Pfam truth. AUPRC uses the existing scorer's denominator: domains whose family occurs in the reference proteome.</p>
<p>Each group is scored across a set of thresholds. These are descriptive benchmark scores, not performance at a threshold selected on separate training data.</p>
<p>Costs still describe the whole search run. They are not new measurements of searching only immune proteins.</p>
<h2>Toxins use a separate query set</h2>
<p>No query in this human benchmark carries the reviewed UniProt Toxin keyword. The <a href="gene-group-toxin.html">toxin page</a> instead uses toxin-labelled peptides from the saved venom retrieval pilot.</p>
<p>Its scores measure retrieval of shared annotations, not Pfam domain boundaries. The page records which saved results were validated and which still need work.</p>
<h2>Where membership comes from</h2>
<p>Reviewed UniProt entries in release 2026_04, retrieved 17 December 2026: <a href="https://www.uniprot.org/keywords/KW-0391">Immunity (KW-0391)</a> and <a href="https://www.uniprot.org/keywords/KW-0800">Toxin (KW-0800)</a>.</p>
<p>These labels were applied after the searches. This is a conservative keyword-based subset, not a complete inventory of immune genes.</p>
<p>A missing keyword does not establish absence of a function. No immune label is inferred from an immunoglobulin domain alone.</p>
<h2>Which saved results can be reused</h2>
<p>The December pilot's complete calls and matching truth can be rescored without searches. This change includes those inputs and their hashes.</p>
<p>The historical results table contains summaries, not per-protein predictions. The pileup table attaches calls to known regions and cannot establish the complete false-positive denominator.</p>
<p>Baseline calls survived in scorer task directories even though their published output directories were empty. Their saved whole-cohort metrics were checked against the frozen truth and target maps before scoring immune proteins. Failed tasks and mismatched inputs are excluded.</p>
<p>Missing group scores do not imply a search failed or never ran. Other truth sets and species remain unmeasured for these groups.</p>
<details><summary>The 89 immune proteins and their evidence</summary><div class="tablebox"><table><thead><tr><th>Accession</th><th>Gene</th><th>Group</th><th>Keyword</th></tr></thead><tbody>{entries}</tbody></table></div></details>'''
    (out / 'gene-groups.html').write_text(layout('Gene groups', 'gene-groups', body, source))
    (out / 'data/gene_groups.json').write_text(json.dumps(summary, indent=2) + '\n')


def build_detail_pages(data, out, layout, source, page_json):
    """Give each biological group its own results and member list."""
    import polars as pl
    folder = data / 'gene_groups'
    summary = json.loads((folder / 'summary.json').read_text())
    members = pl.read_csv(folder / 'membership.tsv', separator='\t')
    results = pl.read_parquet(folder / 'results.parquet')
    baseline = load_baselines(data)
    domains = pl.read_parquet(folder / 'pilot_truth.parquet').group_by('accession').len()
    for group, info in summary['groups'].items():
        if group == 'toxin':
            from toxin_page import build as build_toxin_page
            build_toxin_page(data, out, layout, source, page_json)
            continue
        chosen = members.filter(pl.col('group') == group).join(domains, on='accession', how='left').sort('symbol', 'accession')
        records = results.filter(pl.col('stratum_bin') == group).pivot(
            on='metric', index=['tool', 'setting', 'target_db', 'dedup_or_raw'], values='value').to_dicts()
        if group == 'immune' and baseline:
            records.extend(dict(tool=r['tool'], setting=r['setting'], target_db='QfO '+r['species'],
                                dedup_or_raw=r['dedup_or_raw'], **r['immune']) for r in baseline['validated'])
        for r in records:
            r['tool_label'] = TOOL_LABELS[r['tool']]
        n_tools = len({r['tool'] for r in records})
        group_truth = pl.read_parquet(folder / 'pilot_truth.parquet').join(chosen.select('accession'),on='accession',how='semi')
        reachable_domains = {}
        for species in SPECIES_LABELS:
            target_map = pl.read_parquet(data / f'query_sets/human_midi_plus/truth/pfam/maps/{species}.parquet')
            reachable_domains[species] = group_truth.join(target_map.select('pfam_id').unique(),on='pfam_id',how='semi').height
        payload = {'tool_labels': TOOL_LABELS, 'species_labels': {**SPECIES_LABELS, **UNSCORED_SPECIES}, 'reachable_domains': reachable_domains, 'group': group, 'summary': info, 'results': records, 'members': chosen.to_dicts()}
        navigation = ('<nav class="group-breadcrumb" aria-label="Breadcrumb"><a href="leaderboard.html">All proteins</a> '
                      f' / <span aria-current="page">{info["label"]}</span></nav>')
        facts = (f'<dl class="group-facts"><div><dt>Human proteins</dt><dd>{info["n_queries"]}</dd></div>'
                 f'<div><dt>Known Pfam domains</dt><dd>{info["n_instances"]}</dd></div>'
                 f'<div><dt>Tools scored across species</dt><dd>{n_tools}</dd></div></dl>')
        if records:
            content = '''<section aria-labelledby="group-results-title">
<h2 id="group-results-title">Finding domains in immune proteins</h2>
<p>Scores were recomputed from saved predictions after reproducing each run’s original scores. No searches were rerun. The November baseline calls and December kmerseek pilot use the same domain-transfer rule.</p>
<div class="group-controls">
<label>Search against <select id="group-species">''' + ''.join(f'<option value="{key}">{label} proteins</option>' for key,label in SPECIES_LABELS.items()) + ''.join(f'<option value="{key}">{label} (not scored)</option>' for key,label in UNSCORED_SPECIES.items()) + '''</select></label>
<label>Overlapping predictions <select id="group-calls"><option value="raw">Keep every call</option><option value="dedup">Merge duplicate calls</option></select></label>
</div>
<p id="group-result-caption" aria-live="polite"></p>
<p id="group-missing" class="small" aria-live="polite"></p>
<div class="tablebox"><table id="group-results" data-sortable data-sort-column="1" data-sort-direction="descending"><thead><tr><th scope="col">Tool and setting</th><th scope="col" data-sort-type="number">Fmax</th><th scope="col" data-sort-type="number">AUPRC</th><th scope="col" data-sort-type="number">Median IoU</th></tr></thead><tbody></tbody></table></div>
<details><summary>What the three scores measure</summary>
<p>Fmax measures finding the known domains while limiting wrong calls. AUPRC measures how well correct calls stay above incorrect calls as the score threshold changes.</p>
<p>Median IoU measures overlap between correct predictions and known domains, divided by their combined span. All three scores run from 0 to 1; higher is better.</p>
<p>Here, the target domain boundaries are copied through each alignment onto the query. The historical leaderboard uses the whole aligned query region.</p>
<p>Each subset gets its own score threshold; these are descriptive scores, not performance at a threshold chosen on separate training data.</p>
<p>Fmax averages over proteins. AUPRC counts domains whose family occurs in the searched species. These are domain-finding scores within immune proteins, not predictions of immune function.</p>
</details></section>'''
            entries = ''.join(f'<tr data-member><td>{html.escape(r["symbol"] or r["accession"])}</td>'
                              f'<td><a href="https://www.uniprot.org/uniprotkb/{r["accession"]}/entry">{r["accession"]}</a></td>'
                              f'<td>{r["len"] or 0}</td></tr>' for r in chosen.iter_rows(named=True))
            content += f'''<section aria-labelledby="group-members-title"><h2 id="group-members-title">The {info['n_queries']} immune proteins</h2>
<label for="group-search">Find a gene or accession</label><input id="group-search" type="search" placeholder="e.g. HLA or CD1" autocomplete="off">
<p id="group-member-count" role="status">{chosen.height} proteins</p>
<div class="tablebox group-members"><table id="group-members" data-sortable><thead><tr><th scope="col">Gene</th><th scope="col">UniProt accession</th><th scope="col" data-sort-type="number">Known domains</th></tr></thead><tbody>{entries}</tbody></table></div>
</section>'''
            intro = 'Which search settings find the known domains in these immune proteins?'
        else:
            intro = 'Toxin proteins need their own benchmark query set.'
            content = '''<section class="group-empty"><h2>No toxin proteins in the current query set</h2>
<p>The 998 human benchmark proteins contain no entries labelled with the reviewed UniProt Toxin keyword. There are no toxin scores to compare yet.</p>
<p>This means missing benchmark data, not zero tool performance.</p>
<h3>What is needed for toxin results</h3><p>A toxin query set, its reference annotations, and complete saved predictions from each tool.</p>
<a href="gene-groups.html">Read the data availability check</a></section>'''
        if group == 'immune' and baseline:
            content += f'<section><h2>Saved-result validation</h2><p>{len(baseline["validated"])} call tables reproduced five original scores each before immune scoring. {len(baseline["rejected"])} tables failed validation; {len(baseline["excluded"])} failed task attempts were excluded. <a href="data/gene_groups_baseline_validation.json">Download original scores, reproduced scores and input hashes</a>.</p><p>Mouse reseek is unavailable because its scoring tasks failed. The older kmerseek settings and the direct-Pfam hmmscan reference are not included in this comparison.</p></section>'
        body = navigation + f'<h1>{info["label"]}</h1><p class="group-intro">{intro}</p>' + facts + content
        body += f'''<section class="group-evidence"><h2>Why these proteins belong to this group</h2>
<p>Membership uses the <a href="https://www.uniprot.org/keywords/{info['keyword']}">{info['label']} keyword ({info['keyword']})</a> on reviewed UniProt entries, release 2026_04.</p>
<p>These labels select proteins from the existing 998 human queries. Missing labels do not establish absence of function.</p>
<p><a href="gene-groups.html">Membership rules, saved inputs and score validation</a> · <a href="leaderboard.html">Back to all proteins</a></p></section>'''
        if records:
            body += '<script type="application/json" id="group-data">' + json.dumps(payload).replace('<', '\\u003c') + '</script>'
        filename = f'gene-group-{group}.html'
        head = '<link rel="stylesheet" href="assets/gene-groups.css"><script defer src="assets/sortable-tables.js"></script><script defer src="assets/gene-groups.js"></script>'
        (out / filename).write_text(layout(info['label'], 'gene-group', body, source, head=head,
                                         description=f"{info['label']}: benchmark proteins, domain-finding results and evidence."))
        page_json(out, filename, source, payload)
