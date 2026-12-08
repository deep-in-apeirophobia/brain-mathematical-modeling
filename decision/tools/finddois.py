"""Look up DOIs on Crossref for the reference list in tools/refs.txt (`key | free-text citation`).
Prints `key doi | score | crossref title | year` for review; the reviewed lines go to tools/dois.txt."""
import json, sys, time, urllib.parse, urllib.request
from pathlib import Path
root = Path(__file__).resolve().parent
for line in (root / "refs.txt").read_text().splitlines():
    if not line.strip() or line.startswith("#"):
        continue
    key, q = (x.strip() for x in line.split("|", 1))
    url = "https://api.crossref.org/works?rows=1&query.bibliographic=" + urllib.parse.quote(q)
    try:
        req = urllib.request.Request(url, headers={"User-Agent": "decision-report-bib/1.0 (mailto:none)"})
        it = json.loads(urllib.request.urlopen(req, timeout=40).read())["message"]["items"][0]
        y = (it.get("issued", {}).get("date-parts") or [[None]])[0][0]
        print(f"{key} {it['DOI']} | {it.get('score', 0):.0f} | {(it.get('title') or [''])[0][:90]} | {y}", flush=True)
    except Exception as e:
        print(f"{key} ERROR {e}", flush=True)
    time.sleep(0.3)
