/* Frozen toxin-query results; no live searches. */
(() => {
  'use strict';
  const data = JSON.parse(document.getElementById('toxin-data').textContent);
  const endpoint = document.getElementById('toxin-endpoint');
  const reference = document.getElementById('toxin-reference');
  const table = document.getElementById('toxin-results');
  function readHash() {
    const params = new URLSearchParams(location.hash.slice(1));
    endpoint.value = Object.hasOwn(data.endpoints, params.get('endpoint')) ? params.get('endpoint') : 'target';
    reference.value = params.get('reference') === 'with_family' ? 'with_family' : 'held_out_family';
  }
  function render() {
    const rows = data.results.filter(r => r.endpoint === endpoint.value && r.reference_mode === reference.value);
    table.tBodies[0].replaceChildren();
    for (const row of rows) {
      const tr = document.createElement('tr'); tr.dataset.method = row.method;
      for (const value of [row.label,row.mean_precision_at_budget,row.mean_recall_at_budget,row.mean_candidate_recall]) {
        const td = document.createElement('td');
        td.textContent = typeof value === 'number' ? value.toFixed(3) : value;
        if (typeof value === 'number') td.dataset.sortValue = String(value);
        tr.append(td);
      }
      table.tBodies[0].append(tr);
    }
    window.sortableTables.refresh(table);
    const cohort = data.cohorts.find(r => r.endpoint === endpoint.value && r.reference_mode === reference.value);
    const caption = document.getElementById('toxin-caption');
    if (!cohort || !rows.length) {
      caption.textContent = 'No saved scores for this choice.';
    } else {
      caption.textContent = `${cohort.n_scored} of ${cohort.n_requested} toxin queries scored; ${cohort.n_without_positive} excluded because the reference has no matching annotation. ${rows.length} methods and settings. Chance precision at 10: ${(rows[0].mean_chance_tp_at_budget/10).toFixed(3)}. Each query contributes equally.`;
    }
    history.replaceState(null,'','#endpoint='+endpoint.value+'&reference='+reference.value);
  }
  endpoint.addEventListener('change',render); reference.addEventListener('change',render);
  window.addEventListener('hashchange',()=>{readHash();render();});
  readHash();render();
})();
