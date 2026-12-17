"""Check complete taxonomy coverage, local search, hierarchy, and the home-page routes."""
import gzip
import json
from pathlib import Path

import numpy as np
from playwright.sync_api import sync_playwright
from check_site import serve

ROOT = Path(__file__).resolve().parents[1]
SITE = ROOT / 'docs'
DATA = SITE / 'data/organism/taxonomy'


def main():
    m = json.loads((DATA / 'manifest.json').read_text())
    size = (max(m['node_buckets']) + 1) * m['node_bucket_size']
    nodes = np.zeros(size, dtype=bool)
    names = np.zeros(size, dtype=bool)
    count = 0
    for bucket in m['node_buckets']:
        rows = json.loads(gzip.decompress((DATA / f'nodes/{bucket}.json.gz').read_bytes()))
        for tid, row in rows.items():
            t = int(tid)
            assert not nodes[t] and t // m['node_bucket_size'] == bucket
            nodes[t] = True
            assert row[0] and row[1]
        count += len(rows)
    assert count == m['taxa'] == int(nodes.sum())
    entries = 0
    for first, last, file, n in m['search_shards']:
        rows = json.loads(gzip.decompress((DATA / 'names' / file).read_bytes()))
        assert len(rows) == n and rows[0][0] == first and rows[-1][0] == last
        assert all(first <= r[0] <= last and nodes[r[2]] for r in rows)
        for key, label, tid, rank in rows:
            if key == ' '.join(label.lower().split()): names[tid] = True
        entries += len(rows)
    assert entries == m['search_entries'] and np.array_equal(nodes, names)
    print(f'Every one of {count:,} taxa has a scientific-name search entry; {entries:,} entries checked', flush=True)
    server, base = serve(SITE)
    try:
        with sync_playwright() as pw:
            browser = pw.chromium.launch(channel='chrome', headless=True)
            page = browser.new_page(viewport={'width':1440,'height':1050})
            errors = []
            page.on('pageerror', lambda e: errors.append(str(e)))
            # All search and browsing must work without NCBI or any other live service.
            page.route('**/*', lambda route: route.continue_() if route.request.url.startswith(base) else route.abort())
            for path in ['index.html', 'leaderboard.html']:
                page.goto(base + path)
                page.wait_for_function('window.__lb !== undefined')
                assert page.evaluate("document.getElementById('what-was-tested').compareDocumentPosition(document.getElementById('lb')) & Node.DOCUMENT_POSITION_FOLLOWING")
                assert page.locator('nav.site a').first.get_attribute('href').split('#')[0] == 'index.html'
            page.goto(base + 'index.html')
            page.screenshot(path=str(ROOT/'screenshots/leaderboard-home.png'))
            page.goto(base + 'organism.html')
            for query, tid in [('dinoflagellates',2864), ('choanoflagellates',28009),
                               ('Salpingoeca rosetta',946362), ('Monosiga brevicollis',81824),
                               ('Symbiodinium microadriaticum',2951), ('1',1)]:
                result = page.evaluate('(q) => Taxonomy.search(q)', query)
                assert any(r[1] == tid for r in result), (query, result)
                print(query, 'found', tid, flush=True)
            for tid in [2864,28009,946362,81824,2951,1]:
                page.goto(base+f'taxonomy.html#taxid={tid}')
                page.wait_for_selector('#taxonomy-browser h2')
                page.wait_for_selector('#taxonomy-browser section p')
                assert f'NCBI taxon {tid}' in page.locator('#taxonomy-browser').inner_text()
                assert 'Could not load' not in page.locator('#taxonomy-browser').inner_text()
                if tid in [2864,28009]: assert page.locator('#taxonomy-browser section li').count() > 0
                if tid == 2951: assert page.locator('a[href="organism/symbiodinium_microadriaticum.html"]').count() == 1
            for tid, count in [(2864, 9), (28009, 2)]:
                page.goto(base + f'taxonomy.html#taxid={tid}')
                page.wait_for_selector('#taxonomy-browser details a')
                links = page.locator('#taxonomy-browser details a')
                assert links.count() == count, (tid, links.count())
                urls = links.evaluate_all('(links) => links.map(a => a.href)')
                for url in urls:
                    page.goto(url)
                    assert page.locator('#cards').count() == 1, url
                    assert page.locator('#verdict').count() == 1, url
                    assert 'Could not load' not in page.locator('body').inner_text()
            page.goto(base+'taxonomy.html#taxid=28009')
            page.wait_for_selector('#taxonomy-browser section li')
            page.screenshot(path=str(ROOT/'screenshots/choanoflagellates-taxonomy.png'))
            for width in [1440,375]:
                page.set_viewport_size({'width':width,'height':1000})
                for path in ['index.html','organism.html','taxonomy.html#taxid=2864']:
                    page.goto(base+path)
                    if path.startswith('taxonomy'): page.wait_for_selector('#taxonomy-browser section li')
                    assert page.evaluate('document.documentElement.scrollWidth <= innerWidth'), (path,width)
            # Hold an uncached next-page bucket to exercise real user double-clicks.
            lys = json.loads(gzip.decompress((DATA/'nodes/0.json.gz').read_bytes()))['68']
            first_buckets = {t // 10000 for t in lys[3][:50]}
            held_bucket = next(t // 10000 for t in lys[3][50:56] if t // 10000 not in first_buckets)
            pattern = f'**/taxonomy/nodes/{held_bucket}.json.gz'
            page.set_viewport_size({'width':1440,'height':1050})
            page.goto(base+'taxonomy.html#taxid=68')
            page.reload()
            page.wait_for_selector('#taxonomy-browser section button')
            pending = []
            page.route(pattern, lambda route: pending.append(route))
            page.get_by_role('button', name='Next', exact=True).dblclick(delay=80)
            page.wait_for_timeout(150)
            assert pending, 'next-page request was not held'
            for request in pending: request.continue_()
            page.unroute(pattern)
            page.wait_for_function("document.querySelector('#taxonomy-browser section p').textContent.startsWith('Showing 51')")
            assert page.get_by_role('button', name='Next', exact=True).is_disabled()
            assert page.get_by_role('button', name='Previous', exact=True).is_enabled()
            # A failing request for the old taxon must not replace a new, loaded taxon.
            page.reload()
            page.wait_for_selector('#taxonomy-browser section button')
            pending = []
            page.route(pattern, lambda route: pending.append(route))
            page.get_by_role('button', name='Next', exact=True).click()
            page.wait_for_timeout(150)
            assert pending
            page.locator('nav[aria-label="Taxonomy ancestors"] a').first.click()
            page.wait_for_function("document.querySelector('#taxonomy-browser h1')?.textContent === 'root'")
            page.wait_for_selector('#taxonomy-browser section li')
            for request in pending: request.abort()
            page.unroute(pattern)
            page.wait_for_timeout(250)
            assert page.locator('#taxonomy-browser h1').inner_text() == 'root'
            assert page.locator('#taxonomy-browser section li').count() > 0
            print('Rapid pagination and stale-request failure regressions passed', flush=True)
            assert not errors, errors
            browser.close()
    finally: server.shutdown()
    print('Taxonomy and home-page browser checks passed')


if __name__ == '__main__': main()
