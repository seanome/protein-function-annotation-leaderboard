"""Evidence and data availability for the gene-group filters."""
import csv
import html
import json
from pathlib import Path


def build(data, out, layout, source):
    folder = data / 'gene_groups'
    summary = json.loads((folder / 'summary.json').read_text())
    groups = summary['groups']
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
<p>Measured scores cover the December kmerseek 0.6.0-rc1 pilot: four settings, mouse and zebrafish references, and raw or merged calls.</p>
<p>All 16 complete call tables survived. Recomputing the full query set reproduced all 80 published values before scoring the immune subset.</p>
<p>Every call on an eligible protein is retained, including false positives. Proteins with no hits remain in the recall denominator.</p>
<p>Fmax averages over proteins with Pfam truth. AUPRC uses the existing scorer's denominator: domains whose family occurs in the reference proteome.</p>
<p>Each group gets its own score-threshold sweep. These are descriptive benchmark scores, not performance at a threshold selected on separate training data.</p>
<p>Costs still describe the whole search run. They are not new measurements of searching only immune proteins.</p>
<h2>Why toxin scores are unavailable</h2>
<p>No query in this human benchmark carries the reviewed UniProt Toxin keyword. The toxin view therefore has no score; this is not zero performance.</p>
<p>A toxin benchmark needs toxin query proteins, their reference annotations, and complete predictions from each tool. Existing toxin searches require a separate input audit.</p>
<h2>Where membership comes from</h2>
<p>Reviewed UniProt entries in release 2026_04, retrieved 17 December 2026: <a href="https://www.uniprot.org/keywords/KW-0391">Immunity (KW-0391)</a> and <a href="https://www.uniprot.org/keywords/KW-0800">Toxin (KW-0800)</a>.</p>
<p>These labels were applied after the searches. This is a conservative keyword-based subset, not a complete inventory of immune genes.</p>
<p>A missing keyword does not establish absence of a function. No immune label is inferred from an immunoglobulin domain alone.</p>
<h2>Which saved results can be reused</h2>
<p>The December pilot's complete calls and matching truth can be rescored without searches. This change includes those inputs and their hashes.</p>
<p>The historical results table contains summaries, not per-protein predictions. The pileup table attaches calls to known regions and cannot establish the complete false-positive denominator.</p>
<p>On 17 December, the original historical calls directory contained only the hmmscan table. Other historical searches have not been rescored here.</p>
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
    domains = pl.read_parquet(folder / 'pilot_truth.parquet').group_by('accession').len()
    for group, info in summary['groups'].items():
        chosen = members.filter(pl.col('group') == group).join(domains, on='accession', how='left').sort('symbol', 'accession')
        records = results.filter(pl.col('stratum_bin') == group).pivot(
            on='metric', index=['setting', 'target_db', 'dedup_or_raw'], values='value').to_dicts()
        payload = {'group': group, 'summary': info, 'results': records, 'members': chosen.to_dicts()}
        navigation = ('<nav class="group-breadcrumb" aria-label="Breadcrumb"><a href="leaderboard.html">All proteins</a> '
                      f' / <span aria-current="page">{info["label"]}</span></nav>')
        facts = (f'<dl class="group-facts"><div><dt>Human proteins</dt><dd>{info["n_queries"]}</dd></div>'
                 f'<div><dt>Known Pfam domains</dt><dd>{info["n_instances"]}</dd></div>'
                 f'<div><dt>Tools scored</dt><dd>{1 if records else 0}</dd></div></dl>')
        if records:
            content = '''<section aria-labelledby="group-results-title">
<h2 id="group-results-title">Finding domains in immune proteins</h2>
<p>Only the kmerseek 0.6.0-rc1 pilot has been scored for this group. Other tools have not yet been compared.</p>
<div class="group-controls">
<label>Search against <select id="group-species"><option value="zebrafish">Zebrafish proteins</option><option value="mouse">Mouse proteins</option></select></label>
<label>Overlapping predictions <select id="group-calls"><option value="raw">Keep every call</option><option value="dedup">Merge duplicate calls</option></select></label>
</div>
<p id="group-result-caption" aria-live="polite"></p>
<div class="tablebox"><table id="group-results"><thead><tr><th scope="col">kmerseek setting</th><th scope="col">Fmax</th><th scope="col">AUPRC</th><th scope="col">Median IoU</th></tr></thead><tbody></tbody></table></div>
<details><summary>What the three scores measure</summary>
<p>Fmax measures finding the known domains while limiting wrong calls. AUPRC measures how well correct calls stay above incorrect calls as the score threshold changes.</p>
<p>Median IoU measures overlap between correct predictions and known domains, divided by their combined span. All three scores run from 0 to 1; higher is better.</p>
<p>Fmax averages over proteins. AUPRC counts domains whose family occurs in the searched species. These are domain-finding scores within immune proteins, not predictions of immune function.</p>
</details></section>'''
            entries = ''.join(f'<tr data-member><td>{html.escape(r["symbol"] or r["accession"])}</td>'
                              f'<td><a href="https://www.uniprot.org/uniprotkb/{r["accession"]}/entry">{r["accession"]}</a></td>'
                              f'<td>{r["len"] or 0}</td></tr>' for r in chosen.iter_rows(named=True))
            content += f'''<section aria-labelledby="group-members-title"><h2 id="group-members-title">The {info['n_queries']} immune proteins</h2>
<label for="group-search">Find a gene or accession</label><input id="group-search" type="search" placeholder="e.g. HLA or CD1" autocomplete="off">
<p id="group-member-count" role="status">{chosen.height} proteins</p>
<div class="tablebox group-members"><table id="group-members"><thead><tr><th scope="col">Gene</th><th scope="col">UniProt accession</th><th scope="col">Known domains</th></tr></thead><tbody>{entries}</tbody></table></div>
</section>'''
            intro = 'Which search settings find the known domains in these immune proteins?'
        else:
            intro = 'Toxin proteins need their own benchmark query set.'
            content = '''<section class="group-empty"><h2>No toxin proteins in the current query set</h2>
<p>The 998 human benchmark proteins contain no entries labelled with the reviewed UniProt Toxin keyword. There are no toxin scores to compare yet.</p>
<p>This means missing benchmark data, not zero tool performance.</p>
<h3>What is needed for toxin results</h3><p>A toxin query set, its reference annotations, and complete saved predictions from each tool.</p>
<a href="gene-groups.html">Read the data availability check</a></section>'''
        body = navigation + f'<h1>{info["label"]}</h1><p class="group-intro">{intro}</p>' + facts + content
        body += f'''<section class="group-evidence"><h2>Why these proteins belong to this group</h2>
<p>Membership uses the <a href="https://www.uniprot.org/keywords/{info['keyword']}">{info['label']} keyword ({info['keyword']})</a> on reviewed UniProt entries, release 2026_04.</p>
<p>These labels select proteins from the existing 998 human queries. Missing labels do not establish absence of function.</p>
<p><a href="gene-groups.html">Membership rules, saved inputs and score validation</a> · <a href="leaderboard.html">Back to all proteins</a></p></section>'''
        if records:
            body += '<script type="application/json" id="group-data">' + json.dumps(payload).replace('<', '\\u003c') + '</script>'
        filename = f'gene-group-{group}.html'
        head = '<link rel="stylesheet" href="assets/gene-groups.css"><script defer src="assets/gene-groups.js"></script>'
        (out / filename).write_text(layout(info['label'], 'gene-group', body, source, head=head,
                                         description=f"{info['label']}: benchmark proteins, domain-finding results and evidence."))
        page_json(out, filename, source, payload)
