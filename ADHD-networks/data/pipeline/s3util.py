"""Shared helpers: S3 listing (public bucket, plain HTTPS) and resume-safe parallel download."""
import os, re, time, urllib.request, urllib.parse, html
from concurrent.futures import ThreadPoolExecutor

BUCKET = "https://s3.amazonaws.com/openneuro/"
ROOT = "ds000030/ds000030_R1.0.5/uncompressed/"
DERIV = ROOT + "derivatives/"
GH = "https://raw.githubusercontent.com/OpenNeuroDatasets/ds000030/1.0.0/"
HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.dirname(HERE)
RAW = os.path.join(DATA, "private", "raw")


def _get(url, tries=6):
    for i in range(tries):
        try:
            with urllib.request.urlopen(url, timeout=60) as r:
                return r.read()
        except urllib.error.HTTPError as e:
            if e.code == 404:
                return None
            time.sleep(2 + 3 * i)
        except Exception:
            time.sleep(2 + 3 * i)
    raise RuntimeError("failed: " + url)


def s3_list(prefix, delimiter="/"):
    """Return (keys[(key,size)], common_prefixes) under prefix, paging with marker."""
    keys, prefs, marker = [], [], ""
    while True:
        q = {"prefix": prefix}
        if delimiter:
            q["delimiter"] = delimiter
        if marker:
            q["marker"] = marker
        x = _get(BUCKET + "?" + urllib.parse.urlencode(q)).decode()
        ks = re.findall(r"<Contents><Key>([^<]*)</Key>.*?<Size>(\d+)</Size>", x)
        keys += [(html.unescape(k), int(s)) for k, s in ks]
        prefs += [html.unescape(p) for p in re.findall(r"<CommonPrefixes><Prefix>([^<]*)</Prefix>", x)]
        if "<IsTruncated>true</IsTruncated>" not in x:
            return keys, prefs
        m = re.search(r"<NextMarker>([^<]*)</NextMarker>", x)
        marker = html.unescape(m.group(1)) if m else keys[-1][0]


def fetch(url, dest):
    """Download url to dest unless present; returns 'have', 'ok' or 'missing'."""
    if os.path.exists(dest) and os.path.getsize(dest) > 0:
        return "have"
    b = _get(url)
    if b is None:
        return "missing"
    os.makedirs(os.path.dirname(dest), exist_ok=True)
    tmp = dest + ".part"
    with open(tmp, "wb") as f:
        f.write(b)
    os.replace(tmp, dest)
    return "ok"


def fetch_many(pairs, workers=8):
    """Resume-safe bulk download. Each worker is one curl process that keeps its TLS connection
    alive (a new handshake per file costs seconds on this link). Files are written as *.part and
    renamed as soon as curl reports HTTP 200. Returns 'have'/'ok'/'missing'/'failed' per pair."""
    import subprocess, tempfile, threading
    tmpdir = os.path.join(DATA, "private", "tmp")
    os.makedirs(tmpdir, exist_ok=True)
    todo = [(u, d) for u, d in pairs if not (os.path.exists(d) and os.path.getsize(d) > 0)]
    status = {d: "have" for _, d in pairs}

    def run(chunk):
        cfg = tempfile.NamedTemporaryFile("w", suffix=".curlcfg", dir=tmpdir, delete=False)
        for u, d in chunk:
            os.makedirs(os.path.dirname(d), exist_ok=True)
            cfg.write(f'url = "{u}"\noutput = "{d}.part"\n')
        cfg.close()
        pr = subprocess.Popen(
            ["curl", "-s", "--retry", "4", "--retry-delay", "2", "--connect-timeout", "30", "--max-time", "300",
             "-K", cfg.name, "-w", "%{http_code}\t%{filename_effective}\n"], stdout=subprocess.PIPE, text=True)
        for line in pr.stdout:
            code, _, fn = line.rstrip("\n").partition("\t")
            d = fn[:-5]
            if code == "200" and os.path.exists(fn) and os.path.getsize(fn) > 0:
                os.replace(fn, d)
                status[d] = "ok"
            else:
                if os.path.exists(fn):
                    os.unlink(fn)
                status[d] = "missing" if code in ("404", "403") else "failed"
        pr.wait()
        os.unlink(cfg.name)

    for _ in range(3):
        if not todo:
            break
        for _, d in todo:
            status[d] = "failed"
        th = [threading.Thread(target=run, args=(todo[w::workers],)) for w in range(workers) if todo[w::workers]]
        [t.start() for t in th]
        [t.join() for t in th]
        todo = [(u, d) for u, d in todo if status[d] == "failed"]
    return [status[d] for _, d in pairs]
