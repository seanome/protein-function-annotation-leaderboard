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
    baseline = json.loads((ROOT / 'data/gene_groups/baseline_validation.json').read_text())
    baseline_rows = baseline['validated']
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
        page.get_by_role('link',name='Immune genes',exact=True).click()
        page.wait_for_url('**/gene-group-immune.html*')
        assert page.get_by_role('heading',name='Immune genes',exact=True).is_visible()
        assert page.locator('[data-member]').count() == 89
        values_checked = 0
        for species, calls in itertools.product(['mouse','zebrafish','chicken','ciona','fly','worm','yeast','arabidopsis','ecoli'], ['raw','dedup']):
            page.locator('#group-species').select_option(species)
            page.locator('#group-calls').select_option(calls)
            expected = rows.filter((pl.col('target_db')=='QfO '+species)&(pl.col('dedup_or_raw')==calls))
            actual = page.locator('#group-results tbody tr').evaluate_all('rs => rs.map(r => ({tool:r.dataset.tool,setting:r.dataset.setting, values:[...r.querySelectorAll("td")].slice(1).map(td=>td.textContent)}))')
            baseline_expected = [r for r in baseline_rows if r['species']==species and r['dedup_or_raw']==calls]
            wanted_denominator = baseline_expected[0]['n_group_reachable']
            assert f'AUPRC uses {wanted_denominator} domains' in page.locator('#group-result-caption').inner_text()
            assert len(actual) == len(baseline_expected) + (4 if species in ('mouse','zebrafish') else 0)
            assert sum(r['tool']=='reseek' for r in actual) == (0 if species=='mouse' else 1)
            if species=='mouse': assert 'reseek' in page.locator('#group-missing').inner_text()
            if species=='worm': assert 'kmerseek' in page.locator('#group-missing').inner_text()
            for r in actual:
                for metric, value in zip(['fmax','auprc','median_iou_tp'],r['values']):
                    if r['tool']=='kmerseek_06_pilot':
                        expected_value=expected.filter((pl.col('setting')==r['setting'])&(pl.col('metric')==metric))['value'][0]
                    else:
                        expected_value=next(b['immune'][metric] for b in baseline_expected if b['tool']==r['tool'] and b['setting']==r['setting'])
                    values_checked += 1
                    assert value == f'{expected_value:.3f}', (species,calls,r,metric)
        for unsupported in ['ptroglodytes','all','unknown_reference']:
            page.goto(url + 'gene-group-immune.html#species='+unsupported+'&calls=raw')
            assert page.locator('#group-species').input_value()==unsupported
            assert page.locator('#group-results tbody tr').count()==0
            assert 'No validated immune scores' in page.locator('#group-result-caption').inner_text()
            assert 'species='+unsupported in page.url
        for reference in ['mouse','ptroglodytes','all']:
            page.goto(url + 'leaderboard.html#species='+reference+'&calls=dedup')
            page.get_by_role('link',name='Immune genes',exact=True).click()
            page.wait_for_url('**/gene-group-immune.html*')
            assert page.locator('#group-species').input_value()==reference
            assert page.locator('#group-calls').input_value()=='dedup'
        page.goto(url + 'leaderboard.html#species=ptroglodytes')
        page.locator('#choices summary').click()
        page.locator('[data-row="gene_group"]').get_by_role('button',name='Immune genes',exact=True).click()
        page.wait_for_url('**/gene-group-immune.html*')
        assert page.locator('#group-species').input_value()=='ptroglodytes'
        assert page.locator('#group-results tbody tr').count()==0
        page.locator('#group-species').select_option('zebrafish')
        page.locator('#group-search').fill('HLA')
        assert 0 < page.locator('[data-member]:visible').count() < 89
        assert all('HLA' in t for t in page.locator('[data-member]:visible').all_text_contents())
        page.locator('#group-search').fill('no-such-gene-123')
        assert page.locator('[data-member]:visible').count() == 0
        assert page.locator('#group-member-count').inner_text() == '0 of 89 proteins'
        page.locator('#group-search').fill('')
        page.locator('#group-species').select_option('zebrafish')
        page.locator('#group-calls').select_option('raw')
        page.evaluate('window.scrollTo(0, 0)')
        page.screenshot(path=str(ROOT / 'screenshots/gene-groups-immune.png'))
        page.emulate_media(color_scheme='dark')
        assert page.locator('#group-species').evaluate('e => getComputedStyle(e).backgroundColor') == 'rgb(27, 31, 30)'
        page.emulate_media(color_scheme='light')
        page.reload()
        assert page.locator('#group-species').input_value() == 'zebrafish'
        page.set_viewport_size({'width':375,'height':900})
        assert page.evaluate('document.documentElement.scrollWidth <= innerWidth')
        page.goto(url + 'leaderboard.html')
        page.get_by_role('link',name='Toxins',exact=True).click()
        page.wait_for_url('**/gene-group-toxin.html*')
        assert page.get_by_role('heading',name='Toxins',exact=True).is_visible()
        assert page.get_by_role('heading',name='Retrieval from saved results').is_visible()
        assert page.locator('#toxin-results tbody tr').count() == 17
        assert page.locator('#group-results').count() == 0
        assert page.evaluate('document.documentElement.scrollWidth <= innerWidth')
        page.goto(url + 'leaderboard.html')
        page.locator('#choices summary').click()
        page.locator('[data-row="gene_group"]').get_by_role('button', name='Immune genes',exact=True).click()
        page.wait_for_url('**/gene-group-immune.html*')
        page.goto(url + 'cost.html#truth=pfam&species=mouse&axis=gene_group&stratum=immune')
        page.wait_for_function('document.querySelector("#gene-group-note").textContent.includes("89 of 998")')
        assert not errors, errors
        browser.close()
    server.shutdown()
    print(f'Passed {checked} legacy combinations, dedicated-page navigation, {values_checked} displayed metric values, member search, URL state and mobile layouts.')


if __name__ == '__main__':
    main()
