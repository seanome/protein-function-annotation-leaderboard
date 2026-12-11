#!/usr/bin/env python3
"""Full-page screenshots of each page at 1280 px, light theme, into screenshots/, plus
Figure 1 alone and the leaderboard at phone width."""

import functools
import http.server
import socketserver
import sys
import threading
from pathlib import Path

from playwright.sync_api import sync_playwright

ROOT = Path(__file__).resolve().parents[1]
PAGES = {
    "1_leaderboard": "index.html",
    "2_score_against_cost": "cost.html",
    "3_tool_card_kmerseek": "tools/kmerseek.html",
    "4_coverage": "coverage.html",
    "5_methods": "methods.html",
}


class Quiet(http.server.SimpleHTTPRequestHandler):
    def log_message(self, *args):
        pass


def main() -> None:
    out = ROOT / "screenshots"
    out.mkdir(exist_ok=True)
    httpd = socketserver.TCPServer(("127.0.0.1", 0), functools.partial(Quiet, directory=str(ROOT / "docs")))
    threading.Thread(target=httpd.serve_forever, daemon=True).start()
    base = f"http://127.0.0.1:{httpd.server_address[1]}/"
    with sync_playwright() as p:
        b = p.chromium.launch(channel="chrome", headless=True)
        page = b.new_page(viewport={"width": 1280, "height": 900}, color_scheme="light")
        for name, path in PAGES.items():
            page.goto(base + path)
            page.wait_for_load_state("networkidle")
            page.wait_for_timeout(800)
            page.screenshot(path=str(out / f"{name}.png"), full_page=True)
            print(out / f"{name}.png")
        # Figure 1 alone at twice the pixel density, and the top of the leaderboard on a phone,
        # where the figure's steps start folded.
        fig = b.new_page(viewport={"width": 1280, "height": 900}, color_scheme="light", device_scale_factor=2)
        fig.goto(base + "index.html")
        fig.wait_for_load_state("networkidle")
        fig.wait_for_timeout(800)
        fig.locator("#what-was-tested").screenshot(path=str(out / "figure1_what_was_tested.png"))
        print(out / "figure1_what_was_tested.png")
        phone = b.new_page(viewport={"width": 375, "height": 700}, color_scheme="light", device_scale_factor=2)
        phone.goto(base + "index.html")
        phone.wait_for_load_state("networkidle")
        phone.wait_for_timeout(800)
        phone.screenshot(path=str(out / "figure1_phone_folded.png"))
        print(out / "figure1_phone_folded.png")
        b.close()
    httpd.shutdown()


if __name__ == "__main__":
    sys.exit(main())
