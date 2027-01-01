"""Assemble the standalone report: report/template.html + theme + data + scripts -> report/index.html.

Run after export_report_data.py:  python build_report.py
"""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent


def main():
    rep = HERE / "report"
    quick = "--quick" in sys.argv
    dest = HERE / "results/quick" if quick else rep
    theme = (rep / "theme.css").read_text()
    html = (rep / "template.html").read_text()
    data = (dest / "data.json").read_text().replace("</", "<\\/")
    parts = {"/*__THEME__*/": theme, "/*__DATA__*/": data,
             "/*__BRAINVIEWS__*/": (rep / "brainviews/brainviews.js").read_text(),
             "/*__APP__*/": (rep / "app.js").read_text()}
    for k, v in parts.items():
        assert html.count(k) == 1, k
        html = html.replace(k, v)
    if quick:
        html = html.replace("<main>", "<main><strong>Smoke test only. The commentary describes the full run.</strong>")
    out = dest / "index.html"
    out.write_text(html)
    print("wrote", out, round(out.stat().st_size / 1e3), "kB")


if __name__ == "__main__":
    main()
