"""Palindromes in the contigs (the only sequence analysis of kontiguity; reported, no effect on the call).

A palindrome is a sequence followed, after a spacer of 0 to max_spacer bp, by its reverse complement:
spacer 0 is a perfect palindrome (GAATTC), a spacer > 0 an interrupted palindrome / inverted repeat able to
fold into a hairpin (e.g. the FLP recombination target of the 2-micron plasmid: 13-bp arms, 8-bp spacer).
Every maximal palindrome whose arms are perfect and >= min_arm bp is found. Arms made of one or two bases
only (AAAAA.../TTTTT..., ATATAT..., GCGC...) are ignored: they would swamp AT-rich genomes.

Reported per contig:
  palindromes            number of palindromes
  palindromes_expected   number expected in a random sequence of the same length and base composition
                         ~ n * (max_spacer + 1) * q^min_arm * (1 - q),  q = 2 (pA pT + pC pG)
  palindrome_mean_len    mean length (2 arms + spacer, bp)
  palindrome_max_len     longest palindrome (bp)
"""
import numpy as np

from kontiguity.fasta import read_fasta

COLUMNS = ["palindromes", "palindromes_expected", "palindrome_mean_len", "palindrome_max_len"]
_ENC = np.full(256, 4, dtype=np.int64)
for _i, _c in enumerate("ACGT"):
    _ENC[ord(_c)] = _i
    _ENC[ord(_c.lower())] = _i
_COMP = str.maketrans("ACGTacgtNn", "TGCAtgcaNn")
MAX_PAIRS = 50          # rc occurrences considered per k-mer position (repeats)


def _kmers(a, k):
    n = len(a) - k + 1
    if n <= 0:
        return np.empty(0, np.int64)
    bad = np.convolve((a == 4).astype(np.int64), np.ones(k, np.int64), "valid") > 0
    b = np.where(a == 4, 0, a)
    code = np.zeros(n, np.int64)
    for j in range(k):
        code = code * 4 + b[j:j + n]
    code[bad] = -1
    return code


def _low_complexity(a, k):
    """k-mers made of 1 or 2 bases (any order: AAAA, ATTA, ATAT, GCCG...)."""
    n = len(a) - k + 1
    present = np.zeros((n, 4), bool)
    for b in range(4):
        present[:, b] = np.convolve((a == b).astype(np.int64), np.ones(k, np.int64), "valid") > 0
    return present.sum(1) <= 2


def find(seq, min_arm=10, max_spacer=100):
    """[(start, arm, spacer)] of the maximal palindromes (0-based start of the left arm)."""
    a = _ENC[np.frombuffer(seq.encode(), dtype=np.uint8)]
    n, k = len(a), min_arm
    if n < 2 * k:
        return []
    f = _kmers(a, k)
    f[_low_complexity(a, k)] = -1
    r = _kmers(_ENC[np.frombuffer(seq.translate(_COMP)[::-1].encode(), dtype=np.uint8)], k)
    # r[i] is the reverse complement of the k-mer starting at q = n - k - i (forward coordinates)
    q = (n - k) - np.arange(len(r))
    okr = (r >= 0) & (f[q] >= 0)
    span = np.int64(n + 1)
    rkey = np.sort(r[okr] * span + q[okr])
    okf = f >= 0
    p = np.arange(len(f))[okf]
    key = f[okf] * span
    lo = np.searchsorted(rkey, key + p + k, side="left")                         # q >= p + k (no overlap)
    hi = np.searchsorted(rkey, key + np.minimum(p + k + max_spacer, n), side="right")
    cnt = np.minimum(hi - lo, MAX_PAIRS)
    if not cnt.sum():
        return []
    pp = np.repeat(p, cnt)
    idx = np.repeat(lo, cnt) + (np.arange(cnt.sum()) - np.repeat(np.cumsum(cnt) - cnt, cnt))
    qq = rkey[idx] % span
    # one palindrome = a run of pairs (p, q) on one anti-diagonal p + q, p consecutive
    s = pp + qq
    o = np.lexsort((pp, s))
    s, pp, qq = s[o], pp[o], qq[o]
    new = np.r_[True, (s[1:] != s[:-1]) | (pp[1:] != pp[:-1] + 1)]
    starts = np.flatnonzero(new)
    ends = np.r_[starts[1:], len(s)] - 1
    found = []
    for i0, i1 in zip(starts, ends):
        p0, p1, q1 = int(pp[i0]), int(pp[i1]), int(qq[i1])
        arm = p1 - p0 + k
        spacer = q1 - (p1 + k)
        found.append((p0, arm, spacer))
    # a palindrome lying inside a longer-armed one (nested hairpins) is counted once
    out, kept = [], []
    for p0, arm, sp in sorted(found, key=lambda t: (-t[1], t[0])):
        a0, a1 = p0, p0 + 2 * arm + sp
        if any(b0 <= a0 and a1 <= b1 for b0, b1 in kept):
            continue
        kept.append((a0, a1))
        out.append((p0, arm, sp))
    return sorted(out)


def expected(seq, min_arm=10, max_spacer=100):
    s = seq.upper()
    n = sum(s.count(b) for b in "ACGT")
    if n < 2 * min_arm:
        return 0.0
    p = {b: s.count(b) / n for b in "ACGT"}
    q = 2 * (p["A"] * p["T"] + p["C"] * p["G"])
    return float(n * (max_spacer + 1) * q ** min_arm * (1 - q))


def stats(seq, min_arm=10, max_spacer=100):
    pals = find(seq, min_arm, max_spacer)
    lens = [2 * arm + sp for _, arm, sp in pals]
    return dict(palindromes=len(pals), palindromes_expected=round(expected(seq, min_arm, max_spacer), 1),
                palindrome_mean_len=round(float(np.mean(lens)), 1) if lens else np.nan,
                palindrome_max_len=int(max(lens)) if lens else 0)


def scan(fasta, ids=None, min_arm=10, max_spacer=100):
    """{sequence: stats} for the sequences of a FASTA (only `ids` when given)."""
    want = set(ids) if ids is not None else None
    out = {}
    for h, s in read_fasta(fasta):
        name = h.split()[0]
        if want is None or name in want:
            out[name] = stats(s, min_arm, max_spacer)
    return out


def combine(parts):
    """Stats of a molecule from the stats of its contigs."""
    parts = [x for x in parts if x]
    if not parts:
        return {}
    n = sum(x["palindromes"] for x in parts)
    tot = sum(x["palindromes"] * x["palindrome_mean_len"] for x in parts if x["palindromes"])
    return dict(palindromes=n, palindromes_expected=round(sum(x["palindromes_expected"] for x in parts), 1),
                palindrome_mean_len=round(tot / n, 1) if n else np.nan,
                palindrome_max_len=max(x["palindrome_max_len"] for x in parts))
