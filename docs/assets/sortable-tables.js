/* Sort displayed tables by full-precision values, with missing values last. */
(() => {
  'use strict';
  const states = new WeakMap();
  function refresh(table) {
    const state = states.get(table);
    if (!state) return;
    const headers = [...table.tHead.rows[0].cells];
    const numeric = headers[state.column].dataset.sortType === 'number';
    const value = row => {
      const cell = row.cells[state.column];
      const raw = cell.dataset.sortValue ?? cell.textContent.trim();
      return raw === '' || raw === '—' ? null : numeric ? Number(raw) : raw;
    };
    const rows = [...table.tBodies[0].rows];
    rows.sort((a, b) => {
      const x = value(a), y = value(b);
      const missingX = x === null || (numeric && !Number.isFinite(x));
      const missingY = y === null || (numeric && !Number.isFinite(y));
      if (missingX || missingY) return Number(missingX) - Number(missingY);
      const compared = numeric ? x-y : x.localeCompare(y, 'en', {numeric:true});
      return (state.direction === 'ascending' ? compared : -compared) ||
        a.cells[0].textContent.localeCompare(b.cells[0].textContent, 'en');
    });
    table.tBodies[0].append(...rows);
    headers.forEach((header, i) => {
      header.setAttribute('aria-sort', i === state.column ? state.direction : 'none');
      header.querySelector('.sort-arrow').textContent = i === state.column ? (state.direction === 'ascending' ? ' ▲' : ' ▼') : ' ↕';
    });
  }
  for (const table of document.querySelectorAll('table[data-sortable]')) {
    states.set(table, {column:Number(table.dataset.sortColumn || 0), direction:table.dataset.sortDirection || 'ascending'});
    [...table.tHead.rows[0].cells].forEach((header, column) => {
      const button = document.createElement('button');
      button.type = 'button';
      button.append(document.createTextNode(header.textContent));
      const arrow = document.createElement('span');
      arrow.className = 'sort-arrow'; arrow.setAttribute('aria-hidden','true'); button.append(arrow);
      header.replaceChildren(button);
      button.addEventListener('click', () => {
        const state = states.get(table);
        state.direction = state.column === column ? (state.direction === 'ascending' ? 'descending' : 'ascending') : (header.dataset.sortType === 'number' ? 'descending' : 'ascending');
        state.column = column; refresh(table);
      });
    });
    refresh(table);
  }
  window.sortableTables = {refresh};
})();
