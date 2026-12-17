/* Full pinned NCBI taxonomy. Fetch only the name ranges and node buckets being viewed. */
(function (root) {
  "use strict";
  const base = document.querySelector("[data-base]")?.dataset.base || "";
  const dir = `${base}data/organism/taxonomy/`;
  const cache = new Map();
  const norm = s => s.trim().toLowerCase().replace(/\s+/g, " ");
  async function read(path, compressed = false) {
    if (!cache.has(path)) cache.set(path, (async () => {
      const r = await fetch(path);
      if (!r.ok) throw new Error(`Could not load taxonomy (${r.status})`);
      if (!compressed) return r.json();
      const bytes = new Uint8Array(await r.arrayBuffer());
      if (bytes[0] === 31 && bytes[1] === 139) {
        const stream = new Blob([bytes]).stream().pipeThrough(new DecompressionStream("gzip"));
        return JSON.parse(await new Response(stream).text());
      }
      return JSON.parse(new TextDecoder().decode(bytes));
    })().catch(e => { cache.delete(path); throw e; }));
    return cache.get(path);
  }
  const manifest = () => read(dir + "manifest.json");
  async function node(id, resolveMerged = true) {
    const m = await manifest(), bucket = Math.floor(id / m.node_bucket_size);
    const rows = m.node_buckets.includes(bucket) ? await read(`${dir}nodes/${bucket}.json.gz`, true) : {};
    if (rows[id]) return { id: Number(id), name: rows[id][0], rank: rows[id][1], parent: rows[id][2], children: rows[id][3] };
    if (resolveMerged) {
      const merged = await read(dir + "merged.json.gz", true);
      if (merged[id]) return node(merged[id], false);
    }
    return null;
  }
  async function search(text, limit = 20) {
    const q = norm(text);
    if (/^\d+$/.test(q)) {
      const n = await node(Number(q));
      return n ? [[n.name, n.id, "", n.rank]] : [];
    }
    if (q.length < 2) return [];
    const m = await manifest(), seen = new Set(), out = [];
    for (const [first, last, file] of m.search_shards) {
      if (last < q || first > q + "\uffff") continue;
      const rows = await read(dir + "names/" + file, true);
      for (const [key, label, id, rank] of rows) {
        if (key.startsWith(q) && !seen.has(id)) {
          seen.add(id); out.push([label, id, "", rank]);
          if (out.length === limit) return out;
        }
      }
    }
    return out;
  }
  const href = id => `${base}taxonomy.html#taxid=${id}`;
  root.Taxonomy = { manifest, node, search, href };

  const host = document.getElementById("taxonomy-browser");
  if (!host) return;
  let generation = 0;
  function el(tag, text, parent) {
    const x = document.createElement(tag); x.textContent = text;
    if (parent) parent.appendChild(x); return x;
  }
  function link(n, parent) {
    const a = el("a", n.name, parent); a.href = href(n.id); return a;
  }
  async function render() {
    const current = ++generation;
    host.replaceChildren(); el("p", "Loading taxonomy…", host);
    try {
      const id = Number(new URLSearchParams(location.hash.slice(1)).get("taxid") || 1);
      const n = await node(id);
      if (current !== generation) return;
      host.replaceChildren();
      if (!n) { el("p", `Taxon ${id} is not in this NCBI snapshot.`, host); return; }
      const lineage = [], seen = new Set([n.id]); let ancestor = n;
      while (ancestor.parent !== ancestor.id && !seen.has(ancestor.parent)) {
        ancestor = await node(ancestor.parent);
        if (!ancestor) break;
        seen.add(ancestor.id); lineage.unshift(ancestor);
      }
      if (current !== generation) return;
      const nav = el("nav", "", host); nav.setAttribute("aria-label", "Taxonomy ancestors");
      for (const a of lineage) { link(a, nav); nav.append(" › "); }
      el("h1", n.name, host);
      el("p", `${n.rank} · NCBI taxon ${n.id}`, host);
      const source = el("a", "This taxon at NCBI", host); source.href = `https://www.ncbi.nlm.nih.gov/Taxonomy/Browser/wwwtax.cgi?id=${n.id}`;
      const prebuilt = await read(`${base}data/organism/prebuilt.json`);
      if (current !== generation) return;
      if (prebuilt[n.id]) {
        const p = el("p", "", host), a = el("a", "View annotation data for this species", p);
        a.href = `${base}organism/${prebuilt[n.id]}.html`;
      } else if (n.rank === "species") {
        const p = el("p", "No pre-built annotation page. ", host), a = el("a", "Look up annotation data", p);
        a.href = `${base}organism/live.html#taxid=${n.id}`;
      } else el("p", "Choose a species to see its annotation data. Taxonomy coverage does not mean a tool has been tested on that taxon.", host);
      const annotations = await read(`${base}data/organism/annotation-pages.json`);
      if (current !== generation) return;
      const available = annotations.groups[n.id] || [];
      if (available.length && !prebuilt[n.id]) {
        const details = el("details", "", host);
        details.open = available.length <= 20;
        el("summary", `Annotation pages in this group (${available.length.toLocaleString("en-US")})`, details);
        const list = el("ul", "", details);
        for (const taxid of available) {
          const species = annotations.species[taxid];
          const item = el("li", "", list), a = el("a", species.name, item);
          a.href = `${base}organism/${species.slug}.html`;
        }
      }
      el("h2", `Direct members (${n.children.length.toLocaleString("en-US")})`, host);
      const section = el("section", "", host); let page = 0, request = 0;
      async function children() {
        const ticket = ++request, start = page * 50;
        try {
          const ids = n.children.slice(start, start + 50), members = [];
          for (let i = 0; i < ids.length; i += 6) members.push(...await Promise.all(ids.slice(i, i + 6).map(id => node(id))));
          if (current !== generation || ticket !== request) return;
          section.replaceChildren();
          if (!members.length) { el("p", "No child taxa in this snapshot.", section); return; }
          el("p", `Showing ${start + 1}–${start + members.length} of ${n.children.length.toLocaleString("en-US")}`, section);
          const ul = el("ul", "", section);
          for (const c of members) { const li = el("li", "", ul); link(c, li); li.append(` — ${c.rank}`); }
          for (const [label, delta, disabled] of [["Previous", -1, page === 0], ["Next", 1, start + 50 >= n.children.length]]) {
            const button = el("button", label, section); button.type = "button"; button.disabled = disabled;
            button.onclick = () => {
              const lastPage = Math.max(0, Math.ceil(n.children.length / 50) - 1);
              const next = Math.min(lastPage, Math.max(0, page + delta));
              if (next === page) return;
              page = next;
              section.querySelectorAll("button").forEach(b => { b.disabled = true; });
              children();
            };
          }
        } catch (e) {
          if (current === generation && ticket === request) error(e);
        }
      }
      await children();
    } catch (e) { if (current === generation) error(e); }
  }
  function error(e) { host.replaceChildren(); el("p", `${e.message}. Please reload to try again.`, host); }
  window.addEventListener("hashchange", render); render();
})(window);
