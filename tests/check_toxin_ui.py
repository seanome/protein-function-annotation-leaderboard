"""Validate all toxin values and sortable column directions in a real browser."""
import functools
import http.server
import json
import socketserver
import threading
from pathlib import Path
from playwright.sync_api import sync_playwright
ROOT=Path(__file__).resolve().parents[1]


def check_sort(page, table):
    headers=page.locator(f'{table} thead th')
    for column in range(headers.count()):
        for _ in range(2):
            headers.nth(column).locator('button').click()
            direction=headers.nth(column).get_attribute('aria-sort')
            numeric=headers.nth(column).get_attribute('data-sort-type')=='number'
            values=page.locator(f'{table} tbody tr').evaluate_all('(rs,c)=>rs.map(r=>r.cells[c].dataset.sortValue ?? r.cells[c].textContent)',column)
            if numeric:
                values=[float(v) for v in values]
                assert values==sorted(values,reverse=direction=='descending'),(table,column,direction)
            else:
                # Use the same declared English collation to check the rendered order.
                assert page.locator(f'{table} tbody tr').evaluate_all('''(rs,opts)=>{
                  const v=rs.map(r=>r.cells[opts.c].textContent);
                  return v.every((x,i)=>!i||(opts.d==='ascending'?v[i-1].localeCompare(x,'en',{numeric:true})<=0:v[i-1].localeCompare(x,'en',{numeric:true})>=0));
                }''',{'c':column,'d':direction})


def main():
    class Quiet(http.server.SimpleHTTPRequestHandler):
        def log_message(self,*args):pass
    with socketserver.TCPServer(('127.0.0.1',0),functools.partial(Quiet,directory=str(ROOT/'docs'))) as server:
        threading.Thread(target=server.serve_forever,daemon=True).start()
        url=f'http://127.0.0.1:{server.server_address[1]}/'
        report=json.loads((ROOT/'data/toxins/validation.json').read_text())
        checked=0
        with sync_playwright() as p:
            browser=p.chromium.launch(channel='chrome',headless=True)
            page=browser.new_page(viewport={'width':1280,'height':1000});errors=[]
            page.on('pageerror',lambda e:errors.append(str(e)))
            page.goto(url+'gene-group-toxin.html')
            for cohort in report['toxin_cohorts']:
                page.locator('#toxin-endpoint').select_option(cohort['endpoint'])
                page.locator('#toxin-reference').select_option(cohort['reference_mode'])
                expected={r['method']:r for r in report['toxin_results'] if r['endpoint']==cohort['endpoint'] and r['reference_mode']==cohort['reference_mode']}
                actual=page.locator('#toxin-results tbody tr').evaluate_all('rs=>rs.map(r=>({method:r.dataset.method,values:[...r.cells].slice(1).map(c=>c.textContent)}))')
                assert len(actual)==17
                for row in actual:
                    want=expected[row['method']]
                    assert row['values']==[f'{want[m]:.3f}' for m in ['mean_precision_at_budget','mean_recall_at_budget','mean_candidate_recall']]
                    checked+=3
                assert f"{cohort['n_scored']} of {cohort['n_requested']} toxin queries" in page.locator('#toxin-caption').inner_text()
                check_sort(page,'#toxin-results')
            page.locator('#toxin-endpoint').select_option('target')
            page.locator('#toxin-reference').select_option('held_out_family')
            page.reload();assert page.locator('#toxin-reference').input_value()=='held_out_family'
            page.locator('#toxin-results th').nth(1).locator('button').click()
            if page.locator('#toxin-results th').nth(1).get_attribute('aria-sort')!='descending':
                page.locator('#toxin-results th').nth(1).locator('button').click()
            page.screenshot(path=str(ROOT/'screenshots/toxin-scores.png'))
            page.set_viewport_size({'width':375,'height':900})
            assert page.evaluate('document.documentElement.scrollWidth<=innerWidth')
            page.goto(url+'gene-group-immune.html')
            check_sort(page,'#group-results');check_sort(page,'#group-members')
            page.locator('#group-results th').nth(2).locator('button').click()
            direction=page.locator('#group-results th').nth(2).get_attribute('aria-sort')
            page.locator('#group-species').select_option('mouse')
            assert page.locator('#group-results th').nth(2).get_attribute('aria-sort')==direction
            values=page.locator('#group-results tbody tr').evaluate_all('rs=>rs.map(r=>Number(r.cells[2].dataset.sortValue))')
            assert values==sorted(values,reverse=direction=='descending')
            assert not errors,errors
            browser.close()
        server.shutdown()
    print(f'Passed {checked} toxin values, all table sort columns/directions, filter retention, reload and mobile layout.')


if __name__=='__main__':main()
