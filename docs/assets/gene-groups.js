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
    const requested = params.get('species') || 'zebrafish';
    if (![...species.options].some(o => o.value === requested)) {
      const option = document.createElement('option');
      option.value = requested;
      option.textContent = requested + ' (not scored)';
      species.append(option);
    }
    species.value = requested;
    calls.value = params.get('calls') === 'dedup' ? 'dedup' : 'raw';
  }
  function render() {
    const rows = data.results.filter(r => r.target_db === 'QfO ' + species.value && r.dedup_or_raw === calls.value)
      .sort((a,b) => b.fmax - a.fmax || a.tool.localeCompare(b.tool) || a.setting.localeCompare(b.setting));
    tbody.replaceChildren();
    for (const r of rows) {
      const tr = document.createElement('tr');
      tr.dataset.setting = r.setting;
      tr.dataset.tool = r.tool;
      const settings = {default: 'default options', s7: 'sensitivity 7', s7_iter3: 'sensitivity 7, three rounds', n3: 'three rounds',
        single_seq: 'single-protein profiles', '3di_aa': 'shape letters + amino acids',
        '3di_from_seq': 'shape letters from sequence', verysensitive: 'very sensitive'};
      const label = settings[r.setting] || r.setting.replace('_lcFalse','').replace(/_k(\d+)$/, ', k = $1');
      for (const value of [r.tool_label + ' · ' + label, r.fmax, r.auprc, r.median_iou_tp]) {
        const td = document.createElement('td');
        td.textContent = typeof value === 'number' ? value.toFixed(3) : value;
        if (typeof value === 'number') td.dataset.sortValue = String(value);
        tr.append(td);
      }
      tbody.append(tr);
    }
    window.sortableTables.refresh(document.getElementById('group-results'));
    const label = Object.hasOwn(data.species_labels, species.value) ? data.species_labels[species.value] : species.value;
    document.getElementById('group-result-caption').textContent = rows.length
      ? `${data.summary.n_queries} human immune proteins searched against ${label} proteins. ` +
        `Fmax uses all ${data.summary.n_instances} known domains; AUPRC uses ${data.reachable_domains[species.value]} domains whose family occurs in this reference. ` +
        `${rows.length} settings from ${new Set(rows.map(r => r.tool)).size} tools.`
      : `No validated immune scores for ${label}. Choose a reference with scores; this is missing data, not zero performance.`;
    const present = new Set(rows.map(r => r.tool));
    const missing = Object.keys(data.tool_labels).filter(t => !present.has(t));
    document.getElementById('group-missing').textContent = missing.length
      ? "Not scored for this selection: " + missing.map(t => data.tool_labels[t]).join(", ") + ". Missing scores are not zero." : "";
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
