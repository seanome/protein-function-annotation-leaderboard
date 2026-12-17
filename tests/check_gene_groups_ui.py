"""Check gene-group filters against the saved rows in a real browser."""
import functools
import http.server
import itertools
import json
import socketserver
import threading
from pathlib import Path

import polars as pl
from playwright.sync_api import sync_playwright

ROOT = Path(__file__).resolve().parents[1]


def main():
    class Quiet(http.server.SimpleHTTPRequestHandler):
        def log_message(self, *_):
            pass
    server = socketserver.TCPServer(('127.0.0.1', 0), functools.partial(Quiet, directory=str(ROOT / 'docs')))
    threading.Thread(target=server.serve_forever, daemon=True).start()
    url = f'http://127.0.0.1:{server.server_address[1]}/'
    rows = pl.read_parquet(ROOT / 'data/gene_groups/results.parquet')
    errors = []
    with sync_playwright() as p:
        browser = p.chromium.launch(channel='chrome', headless=True)
        page = browser.new_page(viewport={'width':1280,'height':1000})
        page.on('pageerror', lambda e: errors.append(str(e)))
        page.goto(url + 'leaderboard.html')
        page.wait_for_function('window.__lb !== undefined')
        checked = 0
        for group, truth, calls, species in itertools.product(['immune','toxin'], ['pfam','pfamn','swissprot'], ['raw','dedup'], ['mouse','zebrafish','worm']):
            state = dict(axis='gene_group',stratum=group,truth=truth,calls=calls,species=species,view='all')
            page.evaluate('s => window.__lb.set(s)', state)
            expected = rows.filter((pl.col('stratum_bin')==group)&(pl.col('dedup_or_raw')==calls)&(pl.col('target_db')=='QfO '+species)&(pl.col('metric')=='fmax'))
            if truth != 'pfam': expected=expected.head(0)
            actual = page.locator('#lb tbody tr[data-tool="kmerseek_06_pilot"]').evaluate_all('rs => rs.map(r => ({setting:r.dataset.setting,text:r.querySelector("[data-col=fmax]").textContent.trim()}))')
            for item in actual:
                found = expected.filter(pl.col('setting')==item['setting'])
                assert item['text'] == (f'{found["value"][0]:.3f}' if found.height else 'not scored'), (state,item)
            note=page.locator('#gene-group-note').inner_text()
            assert ('89 of 998' if group=='immune' else '0 of 998') in note
            assert page.locator('#gene-group-note').is_visible()
            checked += 1
        page.goto(url + 'leaderboard.html#truth=pfam&species=zebrafish&axis=gene_group&stratum=immune')
        page.wait_for_function('document.querySelector("#gene-group-note").textContent.includes("89 of 998")')
        assert 'Only one tool' in page.locator('#verdict').inner_text()
        page.locator('#gene-group-note').scroll_into_view_if_needed()
        page.screenshot(path=str(ROOT / 'screenshots/gene-groups-immune.png'))
        page.get_by_role('link',name='Toxins',exact=True).click()
        page.wait_for_function('document.querySelector("#gene-group-note").textContent.includes("0 of 998")')
        assert 'No tool has results' in page.locator('#verdict').inner_text()
        page.get_by_role('link',name='Membership, evidence and available scores').click()
        assert page.get_by_role('heading',name='Immune genes and toxins',exact=True).is_visible()
        page.set_viewport_size({'width':375,'height':900})
        assert page.evaluate('document.documentElement.scrollWidth <= innerWidth')
        page.goto(url + 'cost.html#truth=pfam&species=mouse&axis=gene_group&stratum=immune')
        page.wait_for_function('document.querySelector("#gene-group-note").textContent.includes("89 of 998")')
        assert not errors, errors
        browser.close()
    server.shutdown()
    print(f'Passed {checked} group/filter combinations, missing scores, links, evidence page, mobile width and cost view.')


if __name__ == '__main__':
    main()
