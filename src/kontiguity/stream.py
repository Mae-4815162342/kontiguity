"""Resumable HTTP(S) stream: writes the body of a URL on stdout, reconnecting after network errors and going on
from the byte where it stopped (Range requests), as sralign does for its own URLs.

    python -m kontiguity.stream URL [--retries 30] [--md5 HEX]   | gzip -dc | ...

curl cannot do this inside a pipe: a connection dropped by the server (ENA closes connections that a slow
consumer leaves idle, e.g. while sralign loads its index) ended the whole run before.

A resumed stream must go on exactly at the byte where it stopped, or the reader gets corrupted data (a FASTQ
record cut in the middle, then an invalid gzip stream). So:
  * the body is read as sent (no transfer decoding: positions are bytes of the file);
  * a partial response (206) must start at the requested byte (Content-Range): if it starts earlier the
    extra bytes are skipped, if it starts later the stream asks again without Range and skips;
  * the file must be the same (If-Range with its ETag / Last-Modified, same total size);
  * every resumed answer starts OVERLAP bytes before the position, and these bytes must be the ones already
    written: a server that answers a Range request with other bytes (seen at ENA after a dropped connection,
    which corrupted the reads) is caught there, and the stream asks again for the whole file, skipping;
  * at the end, the number of bytes and, when given (ENA fastq_md5), the MD5 of the whole file are checked:
    a corrupted stream fails with a clear message instead of a silently wrong result.
Every reconnection is logged on stderr with the server's answer (status, Content-Range).
"""
import argparse
import hashlib
import sys
import time

import requests
import urllib3

CHUNK = 1 << 20
OVERLAP = 256 << 10


class Fatal(Exception):
    """An error that retrying cannot fix."""


def _content_range(r):
    """'bytes A-B/T' -> (A, T or None); None when absent or unreadable."""
    cr = r.headers.get("Content-Range", "")
    try:
        unit, rest = cr.split(" ", 1)
        span, tot = rest.split("/", 1)
        return int(span.split("-", 1)[0]), (int(tot) if tot.strip().isdigit() else None)
    except ValueError:
        return None


def stream(url, out, retries=30, timeout=(60, 300), log=sys.stderr, md5=None):
    """Writes the body of url to out; returns the number of bytes. SystemExit(2) on an error that retrying cannot
    fix (HTTP 4xx, not gzip, file changed), SystemExit(3) when the data received is wrong (size, MD5),
    SystemExit(1) after `retries` failures in a row."""
    pos, total, failures, last_fail, validator, no_range = 0, None, 0, -1, None, False
    digest = hashlib.md5() if md5 else None
    tail = bytearray()                   # the last OVERLAP bytes written, checked against every resumed answer
    session = requests.Session()

    def say(msg):
        print(f"[stream] {url}: {msg}", file=log, flush=True)

    while True:
        headers = {"Accept-Encoding": "identity"}
        ov = min(pos, OVERLAP)
        if pos and not no_range:
            headers["Range"] = f"bytes={pos - ov}-"
            if validator:
                headers["If-Range"] = validator
        try:
            with session.get(url, headers=headers, stream=True, timeout=timeout) as r:
                if r.status_code == 416 and total is not None and pos >= total:
                    break
                if 400 <= r.status_code < 500 and r.status_code not in (408, 425, 429):
                    raise Fatal(f"HTTP {r.status_code} {r.reason}")
                r.raise_for_status()
                if r.headers.get("Content-Encoding", "identity") not in ("identity", ""):
                    raise Fatal(f"the server encodes the body ({r.headers['Content-Encoding']})")
                skip, check = 0, None
                if pos:
                    cr = _content_range(r) if r.status_code == 206 else None
                    if r.status_code == 206 and cr is None:
                        raise IOError("partial answer (206) without a readable Content-Range")
                    start = cr[0] if cr else 0                 # 200: the whole file again
                    if start > pos - ov:
                        no_range = True                       # cannot go back: ask for the whole file
                        raise IOError(f"the server answered from byte {start:,} for byte {pos - ov:,}")
                    skip, check = pos - start, bytearray()
                    tot = cr[1] if cr else (int(r.headers["Content-Length"])
                                            if r.headers.get("Content-Length", "").isdigit() else None)
                    if total is not None and tot is not None and tot != total:
                        raise Fatal(f"the file changed during the stream (size {total:,} then {tot:,})")
                    if r.status_code != 206 or start != pos - ov:
                        say(f"HTTP {r.status_code} from byte {start:,} for byte {pos - ov:,}: "
                            f"skipping {skip:,} bytes to byte {pos:,}")
                else:
                    cr = _content_range(r) if r.status_code == 206 else None
                    total = cr[1] if cr else (int(r.headers["Content-Length"])
                                              if r.headers.get("Content-Length", "").isdigit() else None)
                    v = r.headers.get("ETag", "")
                    validator = v if v and not v.startswith("W/") else r.headers.get("Last-Modified") or None
                for b in r.raw.stream(CHUNK, decode_content=False):
                    if not b:
                        continue
                    if skip:
                        k = min(len(b), skip)
                        if skip - k < ov:                      # bytes of the overlap: kept to be compared
                            check += b[max(0, skip - ov):k]
                        b, skip = b[k:], skip - k
                        if skip:
                            continue
                    if check is not None:
                        if bytes(check) != bytes(tail[-ov:]):
                            no_range = True
                            raise IOError(f"the resumed answer (HTTP {r.status_code}, "
                                          f"{r.headers.get('Content-Range', 'no Content-Range')}) does not "
                                          f"match the {ov:,} bytes already written before byte {pos:,}")
                        check = None
                        if failures:
                            say(f"resumed at byte {pos:,}: the {ov:,} bytes of overlap match")
                        if not b:
                            continue
                    if pos == 0 and url.endswith(".gz") and not b.startswith(b"\x1f\x8b"):
                        raise Fatal(f"HTTP {r.status_code} but not gzip data ({b[:80]!r})")
                    out.write(b)
                    if digest:
                        digest.update(b)
                    tail += b
                    if len(tail) > 2 * OVERLAP:
                        del tail[:-OVERLAP]
                    pos += len(b)
                    if pos > last_fail:          # real progress since the last failure
                        failures = 0
            if total is None or pos >= total:
                break
            raise IOError(f"connection closed at byte {pos:,} of {total:,}")
        except BrokenPipeError:
            raise
        except Fatal as e:
            say(f"{e}: not retried")
            raise SystemExit(2)
        except (requests.RequestException, urllib3.exceptions.HTTPError, IOError, OSError) as e:
            failures += 1
            last_fail = max(last_fail, pos)
            if failures > retries:
                say(f"giving up after {retries} retries at byte {pos:,} ({type(e).__name__}: {e})")
                raise SystemExit(1)
            wait = min(60, 2 ** min(failures - 1, 6))
            say(f"{type(e).__name__}: {e}; resuming at byte {pos:,} in {wait} s (attempt {failures}/{retries})")
            time.sleep(wait)
    out.flush()
    if total is not None and pos != total:
        say(f"received {pos:,} bytes, the file has {total:,}")
        raise SystemExit(3)
    if digest and digest.hexdigest() != md5.lower():
        say(f"MD5 {digest.hexdigest()} instead of {md5} (ENA): the data received is corrupted")
        raise SystemExit(3)
    if failures or last_fail >= 0:
        say(f"complete after reconnections: {pos:,} bytes" + (", MD5 checked" if digest else ""))
    return pos


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("url")
    ap.add_argument("--retries", type=int, default=30)
    ap.add_argument("--md5", default=None, help="expected MD5 of the whole file (checked at the end)")
    a = ap.parse_args()
    try:
        stream(a.url, sys.stdout.buffer, a.retries, md5=a.md5 or None)
    except BrokenPipeError:      # the reader stopped (e.g. head): not an error of the stream
        sys.exit(0)


if __name__ == "__main__":
    main()
