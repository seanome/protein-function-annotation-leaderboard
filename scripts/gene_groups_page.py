"""Evidence and data availability for the gene-group filters."""
import csv
import html
import json
from pathlib import Path


def build(data, out, layout, source):
    folder = data / 'gene_groups'
    summary = json.loads((folder / 'summary.json').read_text())
    groups = summary['groups']
    rows = ''.join(f'<tr><td><a href="leaderboard.html#truth=pfam&amp;species=zebrafish&amp;axis=gene_group&amp;stratum={key}">{g["label"]}</a></td>'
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
