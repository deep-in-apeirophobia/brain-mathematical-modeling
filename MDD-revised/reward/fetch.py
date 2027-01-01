"""Download the behavioural files of OpenNeuro ds005356 (CC0) and nothing else.

Usage: python fetch.py /tmp/some-dir
Only *_events.tsv and the questionnaire workbook are requested; no MEG or MRI.
The destination must be outside any git work tree, because the files are participant-level.
"""
import concurrent.futures as cf
import hashlib
import json
import re
import ssl
import sys
import time
import urllib.parse
import urllib.request
from pathlib import Path

HOST = "https://s3.amazonaws.com/openneuro.org"
DATASET = "ds005356"
WORKBOOK = f"{DATASET}/Code/MEG MDD IDs and Quex.xlsx"


def get(url, tries=6):
    for k in range(tries):
        try:
            with urllib.request.urlopen(url, timeout=60) as r:
                return r.read()
        except OSError as e:
            bad_cert = isinstance(getattr(e, "reason", None), ssl.SSLCertVerificationError)
            if bad_cert or k == tries - 1:  # a bad CA bundle does not fix itself; set SSL_CERT_FILE
                raise
            time.sleep(3 * 2**k)  # waits about 90 s in total


def listing(prefix, delimiter=""):
    query = {"list-type": 2, "prefix": prefix, "delimiter": delimiter, "max-keys": 1000}
    text = get(f"{HOST}/?{urllib.parse.urlencode(query)}").decode()
    if "<IsTruncated>true" in text:
        raise RuntimeError(f"listing for {prefix} is truncated")
    return text


def main(dest):
    dest = Path(dest).resolve()
    if any((p / ".git").exists() for p in (dest, *dest.parents)):
        sys.exit("Refusing: participant files must stay outside a git work tree.")
    (dest / "events").mkdir(parents=True, exist_ok=True)
    subjects = re.findall(r"<Prefix>(ds005356/sub-[^<]+)</Prefix>", listing(f"{DATASET}/", "/"))
    with cf.ThreadPoolExecutor(4) as pool:
        pages = pool.map(listing, subjects)
        keys = [k for p in pages for k in re.findall(r"<Key>([^<]+_events\.tsv)</Key>", p)]
        jobs = {k: dest / "events" / k.rsplit("/", 1)[1] for k in keys}
        jobs[WORKBOOK] = dest / "questionnaires.xlsx"
        blobs = list(pool.map(lambda k: get(f"{HOST}/{urllib.parse.quote(k)}"), jobs))
    digest = hashlib.sha256()
    for (key, path), blob in sorted(zip(jobs.items(), blobs)):
        path.write_bytes(blob)
        digest.update(f"{key} {hashlib.sha256(blob).hexdigest()}\n".encode())
    info = {"subject_folders": len(subjects), "event_files": len(keys),
            "manifest_sha256": digest.hexdigest(), "retrieved": time.strftime("%Y-%m-%d", time.gmtime())}
    (dest / "manifest.json").write_text(json.dumps(info, indent=1))
    print(json.dumps(info))


if __name__ == "__main__":
    main(sys.argv[1])
