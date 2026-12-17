/* Organism pages in the browser: the "I work on" box with its suggestions, the page built here
   for a species with no pre-built page, and the Copy command buttons. The answer itself comes
   from organism.js, the same code the build runs. */
(function () {
  "use strict";
  const host = document.querySelector("[data-organism]");
  const page = host ? host.dataset.organism : null;
  const base = host ? host.dataset.base || "" : "";

  // Copy command buttons.
  document.addEventListener("click", async (e) => {
    const b = e.target.closest("button[data-copy]");
    if (!b) return;
    const el = document.getElementById(b.dataset.copy);
    try {
      await navigator.clipboard.writeText(el.textContent);
      b.textContent = "Copied";
    } catch (err) {
      const r = document.createRange(); r.selectNodeContents(el);
      const s = getSelection(); s.removeAllRanges(); s.addRange(r);
      b.textContent = "Selected: press Ctrl+C or ⌘C";
    }
    setTimeout(() => { b.textContent = "Copy command"; }, 2500);
  });

  // ---------------------------------------------------------------- the "I work on" box
  if (page === "search") {
    // A link made for the old home page (the leaderboard, with its filters after #) goes there.
    if (/(^|[#&])(truth|species|axis|calls)=/.test(location.hash)) location.replace("leaderboard.html" + location.hash);
    const input = document.getElementById("species");
    const list = document.getElementById("suggest");
    const status = document.getElementById("suggest-status");
    let active = -1, items = [], seq = 0;
    function hrefFor(it) { return Taxonomy.href(it[1]); }
    function draw(text) {
      list.innerHTML = "";
      items.forEach((it, i) => {
        const li = document.createElement("li");
        li.id = `opt-${i}`; li.setAttribute("role", "option");
        li.setAttribute("aria-selected", i === active ? "true" : "false");
        const a = document.createElement("a");
        a.href = it.href || hrefFor(it);
        a.textContent = it[0];
        const tag = document.createElement("span");
        tag.className = "tag";
        tag.textContent = it[3];
        a.appendChild(tag);
        li.appendChild(a);
        list.appendChild(li);
      });
      list.hidden = items.length === 0;
      input.setAttribute("aria-expanded", items.length ? "true" : "false");
      status.textContent = text || "";
    }
    async function update() {
      const text = input.value.trim(), my = ++seq;
      if (text.length < 2 && !/^\d+$/.test(text)) { items = []; draw(""); return; }
      try {
        const found = await Taxonomy.search(text);
        if (my !== seq) return;
        items = found; active = -1;
        draw(items.length === 20 ? "Showing the first 20 taxa. Type more to narrow the search." :
          items.length ? `${items.length} taxa` : "No matching taxa in this NCBI snapshot.");
      } catch (e) { if (my === seq) { items = []; draw(`Taxonomy could not be loaded: ${e.message}. Please try again.`); } }
    }
    input.addEventListener("input", update);
    input.addEventListener("keydown", (e) => {
      if (e.key === "ArrowDown" || e.key === "ArrowUp") {
        e.preventDefault();
        if (!items.length) return;
        active = (active + (e.key === "ArrowDown" ? 1 : items.length - 1)) % items.length;
        draw(document.getElementById("suggest-status").textContent);
        input.setAttribute("aria-activedescendant", `opt-${active}`);
      } else if (e.key === "Enter") {
        e.preventDefault();
        const it = items[active >= 0 ? active : 0];
        if (it) location.href = it.href || hrefFor(it);
      } else if (e.key === "Escape") { items = []; draw(""); }
    });
  }

  // ---------------------------------------------------------------- a page built here
  if (page === "live") {
    const out = document.getElementById("answer");
    const prog = document.getElementById("progress");
    async function run() {
      const m = location.hash.match(/taxid=(\d+)/);
      if (!m) { out.innerHTML = `<p>No species chosen. <a href="${base}organism.html">Choose one</a>.</p>`; return; }
      const taxid = Number(m[1]);
      try {
        const [S, reviewed, pairs, prebuilt] = await Promise.all(["strata", "reviewed", "pairs", "prebuilt"].map((n) =>
          fetch(`${base}data/organism/${n}.json`).then((r) => r.json())));
        // A pre-built page exists: go there.
        // (#taxid=…&live=1 builds it here anyway; tests/check_organism.py compares the two.)
        if (prebuilt[String(taxid)] && !/live=1/.test(location.hash)) { location.replace(`${base}organism/${prebuilt[String(taxid)]}.html`); return; }
        const L = await Organism.lookupSpecies(taxid, { reviewed, pairs }, (what) => { prog.textContent = `Looking up: ${what}…`; });
        const A = Organism.computeAnswer(L, S);
        A.built = "in this browser, " + new Date().toISOString().slice(0, 10);
        document.title = `${L.common_name ? L.common_name + " (" + L.name + ")" : L.name}: which tools to run`;
        out.innerHTML = Organism.renderAnswer(A, S);
        prog.textContent = "";
        const blob = new Blob([JSON.stringify({ page: "organism/live.html", built_in_browser: true, lookups: L, answer: A }, null, 1)], { type: "application/json" });
        const a = document.getElementById("json-link");
        a.href = URL.createObjectURL(blob); a.download = `${L.slug}.json`; a.hidden = false;
        window.__organismAnswer = { L, A };
      } catch (e) {
        prog.textContent = "";
        out.innerHTML = `<p class="notice">This page could not be built: ${String(e.message || e).replace(/</g, "&lt;")}. UniProt, AlphaFold DB or GoaT did not answer; try again later.</p>`;
        window.__organismAnswer = { error: String(e) };
      }
    }
    window.addEventListener("hashchange", run);
    run();
  }
})();
