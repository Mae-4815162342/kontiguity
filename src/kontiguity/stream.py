"""Resumable HTTP(S) stream: writes the body of a URL on stdout, reconnecting after network errors and going on
from the byte where it stopped (Range requests), as sralign does for its own URLs.

    python -m kontiguity.stream URL [--retries 30]   | gzip -dc | ...

curl cannot do this inside a pipe: a connection dropped by the server (ENA closes connections that a slow
consumer leaves idle, e.g. while sralign loads its index) ended the whole run before.
"""
import argparse
import sys
import time

import requests

CHUNK = 1 << 20


def stream(url, out, retries=30, timeout=(60, 300), log=sys.stderr):
    pos, total, failures, last_fail = 0, None, 0, -1
    session = requests.Session()
    while True:
        headers = {"Range": f"bytes={pos}-"} if pos else {}
        try:
            with session.get(url, headers=headers, stream=True, timeout=timeout) as r:
                if r.status_code == 416 and total is not None and pos >= total:
                    return pos
                r.raise_for_status()
                skip = pos if pos and r.status_code != 206 else 0     # Range ignored: skip what was written
                if total is None:
                    cr = r.headers.get("Content-Range", "")
                    if "/" in cr and cr.rsplit("/", 1)[1].isdigit():
                        total = int(cr.rsplit("/", 1)[1])
                    elif r.headers.get("Content-Length", "").isdigit() and r.status_code == 200:
                        total = int(r.headers["Content-Length"])
                for b in r.iter_content(CHUNK):
                    if skip:
                        if len(b) <= skip:
                            skip -= len(b)
                            continue
                        b, skip = b[skip:], 0
                    out.write(b)
                    pos += len(b)
                    if pos > last_fail:          # real progress since the last failure
                        failures = 0
            if total is None or pos >= total:
                out.flush()
                return pos
            raise IOError(f"connection closed at byte {pos:,} of {total:,}")
        except BrokenPipeError:
            raise
        except (requests.RequestException, IOError, OSError) as e:
            failures += 1
            last_fail = max(last_fail, pos)
            if failures > retries:
                print(f"[stream] {url}: giving up after {retries} retries at byte {pos:,} ({e})", file=log)
                raise SystemExit(1)
            wait = min(60, 2 ** min(failures - 1, 6))
            print(f"[stream] {url}: {e}; resuming at byte {pos:,} in {wait} s (attempt {failures})", file=log)
            time.sleep(wait)


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("url")
    ap.add_argument("--retries", type=int, default=30)
    a = ap.parse_args()
    try:
        stream(a.url, sys.stdout.buffer, a.retries)
    except BrokenPipeError:      # the reader stopped (e.g. head): not an error of the stream
        sys.exit(0)


if __name__ == "__main__":
    main()
