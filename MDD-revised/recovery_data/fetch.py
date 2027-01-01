"""Download the behavioural files of OpenNeuro ds003709 (CC0) and nothing else.

Usage: python -I fetch.py /tmp/some-dir
Only *_task-MMI_events.tsv and participants.tsv are requested; no MRI.
The destination must be outside any git work tree, because the files are participant-level.
"""
import hashlib
import json
import re
import subprocess
import sys
import time
import urllib.parse
import urllib.request
from pathlib import Path

HOST = "https://s3.amazonaws.com/openneuro.org"
DATASET = "ds003709"


def get(url, tries=6):
    for k in range(tries):
        try:
            with urllib.request.urlopen(url, timeout=60) as r:
                return r.read()
        except OSError:
            if k == tries - 1:
                raise
            time.sleep(3 * 2**k)  # waits about 90 s in total


def main(dest):
    dest = Path(dest).resolve()
    dest.mkdir(parents=True, exist_ok=True)
    inside = subprocess.run(["git", "-C", str(dest), "rev-parse", "--is-inside-work-tree"],
                            capture_output=True, text=True).stdout.strip()
    if inside == "true":
        sys.exit("destination is inside a git work tree; choose a temporary directory")
    keys, token = [], None
    while True:
        query = {"list-type": 2, "prefix": f"{DATASET}/sub-", "max-keys": 1000}
        if token:
            query["continuation-token"] = token
        text = get(f"{HOST}/?{urllib.parse.urlencode(query)}").decode()
        keys += re.findall(r"<Key>([^<]+_task-MMI_events\.tsv)</Key>", text)
        m = re.search(r"<NextContinuationToken>([^<]+)<", text)
        if not m:
            break
        token = m.group(1)
    keys.append(f"{DATASET}/participants.tsv")
    manifest = {}
    for key in sorted(keys):
        data = get(f"{HOST}/{urllib.parse.quote(key)}")
        (dest / Path(key).name).write_bytes(data)
        manifest[key] = {"bytes": len(data), "sha256": hashlib.sha256(data).hexdigest()}
    (dest / "manifest.json").write_text(json.dumps(manifest, indent=1))
    print(f"{len(keys)} files, {sum(v['bytes'] for v in manifest.values())} bytes -> {dest}")


if __name__ == "__main__":
    main(sys.argv[1])
