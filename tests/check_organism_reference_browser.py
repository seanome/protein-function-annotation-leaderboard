"""Exercise static and on-demand pages with external services mocked or blocked."""
import json
from pathlib import Path
from urllib.parse import parse_qs, urlparse
from xml.sax.saxutils import escape
from playwright.sync_api import sync_playwright
from check_site import serve

ROOT = Path(__file__).resolve().parents[1]
records = {r['taxid']:r for r in map(json.loads,(ROOT/'data/organism/lookups.jsonl').read_text().splitlines())}
server, base = serve(ROOT/'docs')
try:
    with sync_playwright() as pw:
        browser = pw.chromium.launch(channel='chrome', headless=True)
        page = browser.new_page(viewport={'width':1440,'height':1050})
        errors=[]
        page.on('pageerror',lambda error: errors.append(str(error)))
        def route(request):
            url=request.request.url
            if url.startswith(base):
                request.continue_();return
            if 'efetch.fcgi' in url:
                rec=records[int(parse_qs(urlparse(url).query)['id'][0])]
                def taxon(r):
                    return f'<Taxon><TaxId>{r["taxid"]}</TaxId><ScientificName>{escape(r["name"])}</ScientificName><Rank>{r["rank"]}</Rank></Taxon>'
                lin=''.join(taxon(r) for r in reversed(rec['lineage'][1:]))
                xml=taxon(rec['lineage'][0]).replace('</Taxon>',f'<LineageEx>{lin}</LineageEx></Taxon>')
                request.fulfill(content_type='application/xml',body=f'<TaxaSet>{xml}</TaxaSet>');return
            if '/proteomes/search' in url or 'goat.genomehubs.org' in url:
                request.fulfill(content_type='application/json',body='{"results":[]}');return
            request.abort()
        page.route('**/*',route)
        for tid in [81824,946362,1628268,9606,29159]:
            rec=records[tid]
            page.goto(base+'organism/'+rec['slug']+'.html')
            assert 'The closest species' not in page.locator('body').inner_text()
            assert page.locator('#cards').count()==1
            if rec['mya'] is None:
                assert page.get_by_text('Age unavailable',exact=True).count()==1
                assert page.locator('ol.verdict').count()==0
            if tid==81824:
                page.screenshot(path=str(ROOT/'screenshots/monosiga-reference-fixed.png'))
            page.goto(base+f'organism/live.html#taxid={tid}&live=1')
            page.wait_for_function('window.__organismAnswer !== undefined')
            result=page.evaluate('window.__organismAnswer')
            assert 'error' not in result,result
            expected=rec['mya']['value'] if rec['mya'] else None
            assert result['A']['cards']['relative']['mya']==expected
            if expected is None:
                assert result['A']['verdict']==[]
                assert result['A']['expected_label_fraction_est'] is None
            print(tid,'static and browser pair ages agree:',expected)
        assert not errors,errors
        browser.close()
finally:
    server.shutdown()
