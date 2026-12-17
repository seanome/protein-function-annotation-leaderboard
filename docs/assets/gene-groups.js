/* Dedicated gene-group pages: every score is read from the frozen supplement. */
(() => {
  'use strict';
  const source = document.getElementById('group-data');
  if (!source) return;
  const data = JSON.parse(source.textContent);
  const species = document.getElementById('group-species');
  const calls = document.getElementById('group-calls');
  const tbody = document.querySelector('#group-results tbody');
  function readHash() {
    const params = new URLSearchParams(location.hash.slice(1));
    species.value = ['mouse', 'zebrafish'].includes(params.get('species')) ? params.get('species') : 'zebrafish';
    calls.value = params.get('calls') === 'dedup' ? 'dedup' : 'raw';
  }
  function render() {
    const rows = data.results.filter(r => r.target_db === 'QfO ' + species.value && r.dedup_or_raw === calls.value)
      .sort((a,b) => b.fmax - a.fmax || a.setting.localeCompare(b.setting));
    tbody.replaceChildren();
    for (const r of rows) {
      const tr = document.createElement('tr');
      tr.dataset.setting = r.setting;
      const label = r.setting.replace('_lcFalse','').replace(/_k(\d+)$/, ', k = $1');
      for (const value of [label, r.fmax, r.auprc, r.median_iou_tp]) {
        const td = document.createElement('td');
        td.textContent = typeof value === 'number' ? value.toFixed(3) : value;
        tr.append(td);
      }
      tbody.append(tr);
    }
    document.getElementById('group-result-caption').textContent =
      `${data.summary.n_queries} human immune proteins searched against ${species.value} proteins. ` +
      `${data.summary.n_instances} Pfam domains to find. Four settings, sorted by Fmax.`;
    history.replaceState(null, '', '#species=' + species.value + '&calls=' + calls.value);
  }
  species.addEventListener('change', render);
  calls.addEventListener('change', render);
  window.addEventListener('hashchange', () => { readHash(); render(); });
  const search = document.getElementById('group-search');
  search.addEventListener('input', () => {
    const term = search.value.trim().toLowerCase();
    let visible = 0;
    for (const row of document.querySelectorAll('[data-member]')) {
      row.hidden = !row.textContent.toLowerCase().includes(term);
      if (!row.hidden) visible++;
    }
    document.getElementById('group-member-count').textContent = `${visible} of ${data.members.length} proteins`;
  });
  readHash(); render();
})();
