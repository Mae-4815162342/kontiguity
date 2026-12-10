"""Centromeres of the host chromosomes, detected from the contact map alone.

Principle. In most eukaryotes (Rabl configuration, interphase) the centromeres cluster in the nucleus: they
are the only loci that contact *every other chromosome*. Each inter-chromosomal block (A, B) of the map then
shows one enrichment at (cenA, cenB), usually with the 'X' of the aligned arms around it. The detector looks
for the set of positions that is self-consistent across all the blocks:

1. Coarse pass (resolution with <= ~2000 host bins in total: S. cerevisiae 10 kb, a 60-Mb fungus 50 kb).
   Host chromosomes only, ICE-balanced (bins < 20 % of the median coverage masked); every trans block is
   divided by its mean and winsorised at its 99th percentile. The winsorisation matters: repeat families
   (transposons, rDNA...) give single-bin 'sparks' between all their copies (multi-mapping) that are as
   consistent across chromosomes as the centromeres, but much narrower; once clipped and smoothed they no
   longer compete with the broad centromere cluster.
2. Consensus ("virtual 4C" from all the centromeres). For a chromosome A and the current centromeres cB of
   the others, the profile of A is the mean over partners B of the block (A, B) around column cB, smoothed
   (Gaussian, sigma 1.5 bins). The centromere of A is its maximum; positions are updated until stable.
   Start: per chromosome, the bin with the highest mean (over partners) of the block's smoothed row maximum.
3. Statistics (per chromosome):
   * support: cross-validated. For each partner B, the position of cenA predicted *without* B is checked
     against B's own profile (in its top 10 %, +- 1 bin). Expected ~10-60 % without clustering (selection
     bias included), 80-100 % on real maps;
   * pvalue: alignment of the partners. Each partner's profile is shifted circularly by an independent
     random offset (its peak kept, the alignment lost) and the consensus maximum recomputed (nperm times).
   Genome level first: the centromeres must cluster, i.e. the median support over the chromosomes must be
   >= 60 % of the partners (independently shuffled blocks of S. cerevisiae / R. tricholoma: 25-45 %; real
   maps: 100 %); otherwise no centromere at all. Then a centromere is kept with support >= min_support
   (0.5) x partners and pvalue <= max_p (0.01).
4. Fine pass (finest resolution >= coarse / 5, sparse, strips around the coarse positions): the same
   consensus (sigma 1.5 fine bins), sub-bin position by parabolic interpolation of the peak, and a 95 % interval (start, end) by
   bootstrap over the partners (widened by one fine bin).

S. cerevisiae (16 point centromeres, 8 M contacts): 16/16, median error < 0.5 kb, max < 2 kb (10 kb ->
2 kb). Holocentric species or nuclei without centromere clustering give no centromere rather than wrong ones.

A BED file (chrom, start, end) given with --centromeres replaces the detection.
"""
import os
import warnings

import numpy as np
import pandas as pd

COLUMNS = ["chrom", "start", "end", "position", "support", "partners", "pvalue", "score", "source"]
METHOD = "hic-consensus"

MAX_COARSE_BINS = 2000      # host bins of the coarse (dense) pass
MAX_FINE_BINS = 40000       # host bins of the fine (sparse) pass
SIGMA = 1.5                 # Gaussian smoothing, in coarse bins
CLIP = 99.0                 # winsorisation of every trans block (percentile)
MIN_COV = 0.2               # bins below this share of the median coverage are masked
TOP = 0.10                  # cross-validated support: top share of the partner's profile
MIN_GENOME_SUPPORT = 0.6    # clustering of the centromeres: median support (share of the partners) required


def available():
    """Kept for compatibility: the detection only needs numpy, scipy and cooler."""
    return True


# ----------------------------------------------------------------------------------------------- resolutions
def _resolutions(mcool):
    import cooler
    try:
        return sorted(int(r.rsplit("/", 1)[-1]) for r in cooler.fileops.list_coolers(mcool) if "/resolutions/" in r)
    except Exception:   # noqa: BLE001
        return []


def pick_resolution(resolutions, chrom_lengths, max_bins=MAX_COARSE_BINS):
    """Coarse pass: finest resolution with at most max_bins bins over all the host chromosomes
    (S. cerevisiae, 12 Mb: 10 kb; a 58-Mb genome: 50 kb); the coarsest one if none fits."""
    res = sorted(int(r) for r in resolutions)
    total = float(np.sum(chrom_lengths)) if len(chrom_lengths) else 0.0
    ok = [r for r in res if total / r <= max_bins]
    return ok[0] if ok else res[-1]


def pick_fine(resolutions, coarse, chrom_lengths, factor=5, max_bins=MAX_FINE_BINS):
    """Fine pass: finest resolution >= coarse / factor with at most max_bins host bins (or the coarse one)."""
    total = float(np.sum(chrom_lengths)) if len(chrom_lengths) else 0.0
    ok = [int(r) for r in sorted(resolutions) if coarse / factor <= int(r) <= coarse and total / int(r) <= max_bins]
    return ok[0] if ok else int(coarse)


# ------------------------------------------------------------------------------------------------- matrices
def _host_matrix(clr, chroms):
    """Raw contacts between the host chromosomes (scipy CSR, symmetric) and the bin offsets per chromosome."""
    ext = [clr.extent(c) for c in chroms]
    lo, hi = min(e[0] for e in ext), max(e[1] for e in ext)
    idx = np.concatenate([np.arange(a, b) for a, b in ext]) - lo
    m = clr.matrix(balance=False, sparse=True)[lo:hi, lo:hi].tocsr()
    if len(idx) != hi - lo or np.any(np.diff(idx) != 1):
        m = m[idx][:, idx]
    bounds = np.cumsum([0] + [b - a for a, b in ext])
    return m.astype(np.float64).tocsr(), bounds


def _ice(m, min_cov=MIN_COV, n_iter=300, tol=1e-5):
    """Matrix balancing (ICE) of a sparse symmetric matrix; masked bins get NaN."""
    cov = np.asarray(m.sum(1)).ravel()
    pos = cov[cov > 0]
    if not len(pos):
        return np.full(len(cov), np.nan)
    ok = cov > min_cov * np.median(pos)
    w = ok.astype(float)
    for _ in range(n_iter):
        s = (m @ w) * w
        mu = s[ok].mean()
        if mu <= 0:
            break
        f = np.ones_like(w)
        f[ok] = np.sqrt(s[ok] / mu)
        f[f == 0] = 1
        w = w / f
        if np.abs(f[ok] - 1).max() < tol:
            break
    w[~ok] = np.nan
    return w


def _coarse_blocks(m, bounds, w, clip=CLIP):
    """Balanced trans blocks / block mean, winsorised; NaN on masked bins. Dict {(a, b): array}."""
    d = m.toarray()
    ww = np.nan_to_num(w)
    d *= ww[:, None]
    d *= ww[None, :]
    ok = np.isfinite(w)
    n = len(bounds) - 1
    B = {}
    for a in range(n):
        for b in range(a + 1, n):
            sa, sb = slice(bounds[a], bounds[a + 1]), slice(bounds[b], bounds[b + 1])
            blk = d[sa, sb]
            v = ok[sa][:, None] & ok[sb][None, :]
            if not v.any() or blk[v].sum() <= 0:
                x = np.full(blk.shape, np.nan)
            else:
                mu = blk[v].mean()
                hi = np.percentile(blk[v], clip)
                x = np.where(v, np.minimum(blk, hi) / mu, np.nan)
            B[a, b], B[b, a] = x, x.T
    return B


# ------------------------------------------------------------------------------------------------ smoothing
def _gauss(x, sig):
    """Gaussian kernel values at offsets x."""
    return np.exp(-0.5 * (np.asarray(x, float) / sig) ** 2)


def _smooth1d(num, den, sig, axis=-1):
    """NaN-aware Gaussian smoothing: smooth(num) / smooth(den), NaN where the weight is too small."""
    from scipy.ndimage import gaussian_filter1d
    n = gaussian_filter1d(np.asarray(num, float), sig, axis=axis, mode="nearest")
    d = gaussian_filter1d(np.asarray(den, float), sig, axis=axis, mode="nearest")
    ref = d.max(axis=axis, keepdims=True) if d.size else d
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where((d > 0.2 * ref) & (d > 0), n / d, np.nan)


def _column_profiles(B, a, cen, others, sig):
    """Separable 2D smoothing of the blocks (A, B) at column cB: column step only.
    Returns num, den (partners x bins of A), to be smoothed along A (and permuted for the test)."""
    h = int(np.ceil(3 * sig))
    nums, dens = [], []
    for b in others:
        blk = B[a, b]
        lo, hi = max(0, cen[b] - h), min(blk.shape[1], cen[b] + h + 1)
        g = _gauss(np.arange(lo, hi) - cen[b], sig)
        x = blk[:, lo:hi]
        v = np.isfinite(x)
        nums.append((np.where(v, x, 0.0) * g).sum(1))
        dens.append((v * g).sum(1))
    return np.array(nums), np.array(dens)


def _profiles(num, den, sig):
    """Per-partner smoothed profiles (partners x bins)."""
    return _smooth1d(num, den, sig, axis=1)


def _consensus(P):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        return np.nanmean(P, 0)


def _argmax(p):
    return int(np.nanargmax(p)) if np.isfinite(p).any() else -1


def _parabolic(p, i):
    """Sub-bin position of the maximum i of p."""
    if 0 < i < len(p) - 1 and np.all(np.isfinite(p[i - 1:i + 2])):
        y0, y1, y2 = p[i - 1:i + 2]
        d = y0 - 2 * y1 + y2
        if d < 0:
            return i + float(np.clip(0.5 * (y0 - y2) / d, -0.5, 0.5))
    return float(i)


# ------------------------------------------------------------------------------------------------ the search
def _initial(B, n, sig):
    """Bin with the highest mean (over partners) of the smoothed row maxima of the blocks."""
    from scipy.ndimage import gaussian_filter
    cen = []
    for a in range(n):
        rows = []
        for b in range(n):
            if b == a:
                continue
            x = B[a, b]
            v = np.isfinite(x)
            num = gaussian_filter(np.where(v, x, 0.0), sig, mode="nearest")
            den = gaussian_filter(v.astype(float), sig, mode="nearest")
            with np.errstate(invalid="ignore", divide="ignore"):
                s = np.where(den > 0.2, num / den, np.nan)
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", RuntimeWarning)
                rows.append(np.nanmax(s, 1))
        c = _consensus(np.array(rows))
        p = _smooth1d(np.nan_to_num(c), np.isfinite(c).astype(float), sig)
        cen.append(max(_argmax(p), 0))
    return cen


def _iterate(B, n, sig, cen, max_iter=50):
    for _ in range(max_iter):
        new = []
        for a in range(n):
            others = [b for b in range(n) if b != a]
            p = _consensus(_profiles(*_column_profiles(B, a, cen, others, sig), sig))
            new.append(_argmax(p) if np.isfinite(p).any() else cen[a])
        if new == cen:
            break
        cen = new
    return cen


def _support(P, tol=1, top=TOP):
    """Cross-validated support: partners whose own profile ranks the position predicted without them in its
    top share."""
    k = P.shape[0]
    if k < 2:
        return np.nan
    v = np.isfinite(P)
    s, c = np.where(v, P, 0).sum(0), v.sum(0)
    n = 0
    for i in range(k):
        if not v[i].any():
            continue
        with np.errstate(invalid="ignore", divide="ignore"):
            m = (s - np.where(v[i], P[i], 0)) / (c - v[i])
        j = _argmax(np.where(np.isfinite(m), m, np.nan))
        if j < 0:
            continue
        win = P[i, max(0, j - tol):j + tol + 1]
        if np.isfinite(win).any():
            n += bool(np.nanmax(win) >= np.nanquantile(P[i], 1 - top))
    return n


def _pvalue(num, den, sig, nperm, rng):
    """Consistency across partners: every partner's profile is shifted circularly by an independent random
    offset (its own peak is kept, the alignment between partners is not) and the maximum of the smoothed
    consensus recomputed. Independent of the width of the peak (point or regional centromeres)."""
    obs = np.nanmax(_consensus(_profiles(num, den, sig)))
    k, n = num.shape
    if not np.isfinite(obs) or k < 2 or n < 3:
        return 1.0
    ar = np.arange(n)
    rows = np.arange(k)[:, None]
    ge = 0
    for _ in range(nperm):
        idx = (ar[None, :] + rng.integers(0, n, k)[:, None]) % n
        ge += np.nanmax(_consensus(_profiles(num[rows, idx], den[rows, idx], sig))) >= obs
    return (1 + ge) / (1 + nperm)


def _search(p, r0, c, W):
    """Profile p of a strip starting at bin r0, NaN outside c +- W (search window)."""
    x = np.arange(len(p)) + r0
    return np.where(np.abs(x - c) <= W, p, np.nan)


def _fine(clr_f, chroms, coarse_res, cen_bp, keep, sig=SIGMA, n_boot=200, rng=None):
    """Fine pass on strips: rows +- 2 coarse bins around cenA, columns weighted around every cenB.
    Returns {chromosome index: (position, lo95, hi95, first strip bin, consensus profile)} and the resolution."""
    res = clr_f.binsize
    m, bounds = _host_matrix(clr_f, chroms)
    w = _ice(m)
    ww = np.nan_to_num(w)
    n = len(chroms)
    lab = np.repeat(np.arange(n), np.diff(bounds))
    ok = np.isfinite(w)
    # expected per trans block: mean balanced contact over the valid pairs of bins
    coo = m.tocoo()
    val = coo.data * ww[coo.row] * ww[coo.col]
    tot = np.zeros((n, n))
    np.add.at(tot, (lab[coo.row], lab[coo.col]), val)
    nv = np.array([ok[bounds[i]:bounds[i + 1]].sum() for i in range(n)], float)
    with np.errstate(invalid="ignore", divide="ignore"):
        exp = tot / np.outer(nv, nv)
    h = int(np.ceil(3 * sig))
    W = int(np.ceil(2 * coarse_res / res))      # search: +- 2 coarse bins around the coarse position
    mb = m.multiply(ww[:, None]).multiply(ww[None, :]).tocsr()
    pos = {a: cen_bp[a] / res - 0.5 for a in keep}
    ref = {a: int(round(pos[a])) for a in keep}
    rng = rng or np.random.default_rng(0)
    prof = {}
    for _ in range(5):
        prof = {}
        for a in keep:
            la = bounds[a + 1] - bounds[a]
            r0, r1 = max(0, ref[a] - W - h), min(la, ref[a] + W + h + 1)
            strip = mb[bounds[a] + r0:bounds[a] + r1].toarray()
            vr = ok[bounds[a] + r0:bounds[a] + r1]
            nums, dens = [], []
            for b in keep:
                if b == a or not np.isfinite(exp[a, b]) or exp[a, b] <= 0:
                    continue
                cb = int(round(pos[b]))
                lb = bounds[b + 1] - bounds[b]
                lo, hi = max(0, cb - h), min(lb, cb + h + 1)
                x = strip[:, bounds[b] + lo:bounds[b] + hi] / exp[a, b]
                v = vr[:, None] & ok[bounds[b] + lo:bounds[b] + hi][None, :]
                if v.any():
                    x = np.minimum(x, max(np.percentile(x[v], CLIP), 1e-12))
                g = _gauss(np.arange(lo, hi) - cb, sig)
                nums.append((np.where(v, x, 0) * g).sum(1))
                dens.append((v * g).sum(1))
            if nums:
                prof[a] = (r0, _profiles(np.array(nums), np.array(dens), sig))
        new = {}
        for a, (r0, P) in prof.items():
            p = _search(_consensus(P), r0, ref[a], W)
            i = _argmax(p)
            new[a] = r0 + _parabolic(p, i) if i >= 0 else pos[a]
        moved = max((abs(new[a] - pos[a]) for a in new), default=0)
        pos.update(new)
        if moved < 0.5:
            break
    out = {}
    for a, (r0, P) in prof.items():
        k = P.shape[0]
        boots = []
        for _ in range(n_boot):
            p = _search(_consensus(P[rng.integers(0, k, k)]), r0, ref[a], W)
            i = _argmax(p)
            if i >= 0:
                boots.append(r0 + _parabolic(p, i))
        lo, hi = np.percentile(boots, [2.5, 97.5]) if boots else (pos[a], pos[a])
        c = pos[a]
        if abs(pos[a] - ref[a]) >= W - 0.5:
            # the fine maximum is on the edge of the search window: the fine signal does not resolve the
            # coarse peak; keep the coarse position, the interval covers both
            c = cen_bp[a] / res - 0.5
            lo, hi = min(lo, c - coarse_res / res), max(hi, c + coarse_res / res)
        # + one bin on each side: the bootstrap over partners ignores the binning
        out[a] = ((c + 0.5) * res, (lo - 0.5) * res, (hi + 1.5) * res, r0, _consensus(P))
    return out, res


def detect(mcool, chromosomes, resolution=None, min_support=0.5, max_p=0.01, nperm=200, logger=None,
           diagnostics=False, seed=0, min_genome_support=MIN_GENOME_SUPPORT):
    """Centromeres of `chromosomes` (DataFrame COLUMNS, kept ones only) and the coarse resolution used.
    resolution: fine resolution (default: finest >= coarse / 5). diagnostics=True also returns a dict with
    the coarse map, the profiles and every chromosome (kept or not) for plot()."""
    import cooler
    rng = np.random.default_rng(seed)
    rs = _resolutions(mcool)
    if rs:
        lens0 = cooler.Cooler(f"{mcool}::/resolutions/{rs[0]}").chromsizes
        chroms = [c for c in chromosomes if c in lens0.index]
        lens = [int(lens0[c]) for c in chroms]
        coarse = pick_resolution(rs, lens)
        clr = cooler.Cooler(f"{mcool}::/resolutions/{coarse}")
    else:
        clr = cooler.Cooler(mcool)
        coarse = clr.binsize
        chroms = [c for c in chromosomes if c in clr.chromnames]
        lens = [int(clr.chromsizes[c]) for c in chroms]
    keep_len = [(c, L) for c, L in zip(chroms, lens) if L >= 4 * coarse]        # at least 4 coarse bins
    chroms, lens = [c for c, _ in keep_len], [L for _, L in keep_len]
    empty = pd.DataFrame(columns=COLUMNS)
    if len(chroms) < 2:
        if logger:
            logger.info("[describe] centromeres: fewer than 2 host chromosomes long enough, no detection")
        return (empty, coarse, None) if diagnostics else (empty, coarse)
    n = len(chroms)
    m, bounds = _host_matrix(clr, chroms)
    w = _ice(m)
    B = _coarse_blocks(m, bounds, w)
    sig = SIGMA
    cen = _iterate(B, n, sig, _initial(B, n, sig))
    rows, prof, keep = [], {}, []
    for a in range(n):
        others = [b for b in range(n) if b != a]
        num, den = _column_profiles(B, a, cen, others, sig)
        P = _profiles(num, den, sig)
        p = _consensus(P)
        sup = _support(P)
        pv = _pvalue(num, den, sig, nperm, rng)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            score = float(np.log2(np.nanmax(p) / np.nanmedian(p))) if np.isfinite(p).any() else np.nan
        need = max(1, int(np.ceil(min_support * len(others)))) if len(others) >= 2 else 0
        ok = bool(pv <= max_p and (np.isnan(sup) or sup >= need))
        prof[a] = p
        rows.append(dict(chrom=chroms[a], i=a, support=sup, partners=len(others), pvalue=round(pv, 4),
                         score=round(score, 3), kept=ok, position=int((_parabolic(p, cen[a]) + 0.5) * coarse)))
        if ok:
            keep.append(a)
    # clustering of the centromeres in this nucleus: median cross-validated support over the chromosomes
    fr = [r["support"] / r["partners"] for r in rows if r["partners"] >= 2 and not np.isnan(r["support"])]
    genome_support = float(np.median(fr)) if fr else np.nan
    clustered = np.isnan(genome_support) or genome_support >= min_genome_support
    if not clustered:
        for r in rows:
            r["kept"] = False
        keep = []
    # fine pass
    fine_res = coarse
    if len(keep) >= 2:
        if resolution:
            fine_res = int(resolution)
        elif rs:
            fine_res = pick_fine(rs, coarse, lens)
        if fine_res != coarse:
            try:
                clr_f = cooler.Cooler(f"{mcool}::/resolutions/{fine_res}")
                fine, fine_res = _fine(clr_f, chroms, coarse, {r["i"]: r["position"] for r in rows}, keep,
                                       rng=rng)
                for r in rows:
                    if r["i"] in fine:
                        x = fine[r["i"]]
                        r["position"], r["start"], r["end"] = int(x[0]), int(x[1]), int(x[2])
                        r["fine"] = x
            except Exception as e:   # noqa: BLE001
                if logger:
                    logger.warning(f"[describe] centromeres: fine pass at {fine_res} bp failed ({e}); "
                                   "coarse positions kept")
                fine_res = coarse
    for r in rows:
        if "start" not in r:
            r["start"], r["end"] = int(max(0, r["position"] - coarse)), int(r["position"] + coarse)
        r["start"] = int(min(r["start"], r["position"]))
        r["end"] = int(max(r["end"], r["position"] + 1))
    src = f"{METHOD}@{coarse}" + (f"/{fine_res}" if fine_res != coarse else "")
    allrows = pd.DataFrame([{**{k: r[k] for k in COLUMNS if k != "source"}, "source": src, "kept": r["kept"],
                             "i": r["i"]} for r in rows])
    out = allrows[allrows.kept][COLUMNS].reset_index(drop=True)
    for c in ("start", "end", "position", "partners"):
        out[c] = out[c].astype(int)
    if logger and not clustered:
        logger.info(f"[describe] centromeres: no clustering of the centromeres in this map (median cross-validated "
                    f"support {genome_support:.0%} < {min_genome_support:.0%}): no centromere")
    elif logger:
        kb = (lambda r: f"{r // 1000} kb" if r >= 1000 else f"{r} bp")
        logger.info(f"[describe] centromeres (Hi-C consensus, {kb(coarse)}"
                    + (f" -> {kb(fine_res)}" if fine_res != coarse else "")
                    + f"): {len(out)}/{n} chromosome(s) with a cross-validated support >= {min_support:.0%} of the "
                      f"other chromosomes and p <= {max_p}")
    if not diagnostics:
        return out, coarse
    d = m.toarray()
    ww = np.nan_to_num(w)
    diag = dict(chroms=chroms, bounds=bounds, coarse=coarse, fine=fine_res, map=d * ww[:, None] * ww[None, :],
                mask=np.isfinite(w), profiles=prof, table=allrows, min_support=min_support, max_p=max_p,
                genome_support=genome_support, clustered=clustered,
                fine_profiles={r["i"]: r["fine"] for r in rows if "fine" in r})
    return out, coarse, diag


# ---------------------------------------------------------------------------------------------- input/output
def read_bed(path, chromosomes):
    t = pd.read_csv(path, sep="\t", header=None, comment="#", usecols=[0, 1, 2], names=["chrom", "start", "end"])
    t = t[t.chrom.astype(str).isin(chromosomes)]
    out = pd.DataFrame(dict(chrom=t.chrom.astype(str), start=t.start.astype(int), end=t.end.astype(int),
                            position=((t.start + t.end) // 2).astype(int)))
    for c in ("support", "partners", "pvalue", "score"):
        out[c] = np.nan
    out["source"] = "bed"
    return out.drop_duplicates("chrom")[COLUMNS].reset_index(drop=True)


def write_bed(t, path):
    """BED of the detected centromeres (start, end: 95 % interval; name: chrom_CEN:position; score: support)."""
    with open(path, "w") as fh:
        fh.write("# kontiguity centromeres: chrom, start, end (95 % interval), name, support (partners)\n")
        for r in t.itertuples():
            s = "." if pd.isna(r.support) else int(r.support)
            fh.write(f"{r.chrom}\t{int(r.start)}\t{int(r.end)}\t{r.chrom}_CEN:{int(r.position)}\t{s}\n")


def _cached(path_cache, mcool):
    """Cached table of the current method, or None (chromosight tables of kontiguity 0.5.4-0.5.5 are redone)."""
    if not (os.path.isfile(path_cache) and os.path.getmtime(path_cache) >= os.path.getmtime(mcool)):
        return None
    t = pd.read_csv(path_cache, sep="\t")
    if not set(COLUMNS) <= set(t.columns) or (len(t) and not str(t.source.iloc[0]).startswith(METHOD)):
        return None
    if not len(t) and not os.path.isfile(path_cache + ".checked"):
        return None
    return t


def get(path_cache, mcool, chromosomes, cfg, logger=None, figure=None, species=""):
    """Cached centromere table (path_cache) or a new detection / the BED of the configuration.
    figure: also draw the detection (diagnostic figure) at this path (without extension); a BED of the
    detection is written next to path_cache."""
    bed = cfg.get("centromeres_bed")
    if bed:
        t = read_bed(bed, chromosomes)
        if logger:
            logger.info(f"[describe] centromeres from {bed}: {len(t)}/{len(chromosomes)} chromosome(s)")
        return t
    t = _cached(path_cache, mcool)
    if t is not None and (figure is None or any(os.path.isfile(f"{figure}.{x}") for x in ("png", "pdf", "svg"))):
        return t
    t, _, diag = detect(mcool, chromosomes, cfg.get("centromere_resolution") or None,
                        cfg.get("centromere_min_support", 0.5), cfg.get("centromere_max_p", 0.01),
                        int(cfg.get("centromere_permutations", 200)), logger=logger, diagnostics=True)
    os.makedirs(os.path.dirname(path_cache) or ".", exist_ok=True)
    t.to_csv(path_cache, sep="\t", index=False)
    open(path_cache + ".checked", "w").close()
    write_bed(t, os.path.splitext(path_cache)[0] + ".bed")
    if figure and diag is not None:
        try:
            plot(diag, figure, species=species, formats=cfg.get("formats", ["png"]))
        except Exception as e:   # noqa: BLE001
            if logger:
                logger.warning(f"[describe] centromere figure failed ({e})")
    return t


# ------------------------------------------------------------------------------------------------ the figure
def plot(diag, out, species="", formats=("png",)):
    """Diagnostic figure: balanced map of the host chromosomes with the centromeres, and the consensus
    profile of every chromosome (virtual 4C from the other centromeres) with the call."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.gridspec import GridSpec
    ch, b, res, T = diag["chroms"], diag["bounds"], diag["coarse"], diag["table"]
    n = len(ch)
    ncol = 2 if n > 6 else 1
    nrow = int(np.ceil(n / ncol))
    fig = plt.figure(figsize=(18, max(9.5, 1.15 * nrow + 1.8)))
    gs = GridSpec(nrow, 1 + ncol, figure=fig, width_ratios=[1.6] + [1] * ncol, wspace=0.16, hspace=0.95,
                  left=0.04, right=0.985, top=0.91, bottom=0.07)
    ax = fig.add_subplot(gs[:, 0])
    M = diag["map"].copy()
    M[~diag["mask"], :] = np.nan
    M[:, ~diag["mask"]] = np.nan
    pos = M[np.isfinite(M) & (M > 0)]
    with np.errstate(divide="ignore", invalid="ignore"):
        L = np.log10(np.where(M > 0, M, np.nan))
    vmin, vmax = np.nanpercentile(np.log10(pos), [5, 99.6]) if len(pos) else (0, 1)
    cmap = plt.get_cmap("afmhot_r").copy()
    cmap.set_bad("#E8E8E8")
    ax.imshow(L, cmap=cmap, vmin=vmin, vmax=vmax, interpolation="nearest")
    for x in b[1:-1]:
        ax.axhline(x - 0.5, color="#3060A0", lw=0.5)
        ax.axvline(x - 0.5, color="#3060A0", lw=0.5)
    kept = {r.i: b[r.i] + r.position / res - 0.5 for r in T.itertuples() if r.kept}
    rad = max(2.5, 0.007 * b[-1])
    for i, x in kept.items():
        for j, y in kept.items():
            if i != j:
                ax.add_patch(plt.Circle((x, y), radius=rad, fill=False, color="#00A6D6", lw=0.8))
    for r in T.itertuples():
        x = b[r.i] + r.position / res - 0.5
        col = "#00A6D6" if r.kept else "#9A9A9A"
        ax.plot([x], [-0.013 * b[-1]], marker="v", color=col, ms=7, clip_on=False)
        ax.plot([-0.013 * b[-1]], [x], marker=">", color=col, ms=7, clip_on=False)
    ticks = (b[:-1] + b[1:]) / 2
    short = _short_names(ch)
    ax.set_xticks(ticks, short, rotation=90, fontsize=7)
    ax.set_yticks(ticks, short, fontsize=7)
    ax.tick_params(axis="both", pad=11, length=0)
    ax.set_xlim(-0.5, b[-1] - 0.5)
    ax.set_ylim(b[-1] - 0.5, -0.5)
    ax.set_title(f"Host chromosomes, balanced contacts ({_fmt(res)}); circles: pairs of detected centromeres",
                 fontsize=10, pad=16)
    for k, r in enumerate(T.itertuples()):
        a = fig.add_subplot(gs[k % nrow, 1 + k // nrow])
        p = diag["profiles"][r.i]
        x = (np.arange(len(p)) + 0.5) * res / 1e6
        bad = ~diag["mask"][b[r.i]:b[r.i + 1]]
        for j in np.where(bad)[0]:
            a.axvspan(j * res / 1e6, (j + 1) * res / 1e6, color="#DDDDDD", lw=0)
        col = "#00A6D6" if r.kept else "#9A9A9A"
        a.axvspan(r.start / 1e6, r.end / 1e6, color=col, alpha=0.3, lw=0)
        a.plot(x, p, color="#2F6FA3", lw=1.0)
        fp = diag.get("fine_profiles", {}).get(r.i)
        if fp is not None:
            yy = fp[4]
            xx = (fp[3] + np.arange(len(yy)) + 0.5) * diag["fine"] / 1e6
            a.plot(xx, yy, color="#C0392B", lw=0.9, alpha=0.9)
        a.axvline(r.position / 1e6, color=col, lw=1.0, ls="-" if r.kept else "--")
        a.set_xlim(0, len(p) * res / 1e6)
        sup = "-" if pd.isna(r.support) else f"{int(r.support)}/{r.partners}"
        verdict = f"CEN {r.position / 1e6:.3f} Mb" if r.kept else "no centromere"
        a.set_title(f"{r.chrom}: {verdict}   (support {sup}, p = {r.pvalue:.3g})", fontsize=8.5,
                    color="black" if r.kept else "#777777")
        a.tick_params(labelsize=7)
        if k % nrow == nrow - 1 or k == n - 1:
            a.set_xlabel("position (Mb)", fontsize=8)
    nk = int(T.kept.sum())
    fine = f", red: fine pass {_fmt(diag['fine'])}" if diag["fine"] != res else ""
    fig.suptitle(f"{species + ': ' if species else ''}centromeres detected from Hi-C — {nk}/{n} chromosomes\n"
                 f"profiles: contacts with the centromeres of the other chromosomes / block mean (blue: "
                 f"{_fmt(res)}{fine}); band: 95 % interval; grey: masked bins", fontsize=10.5)
    for f in formats:
        fig.savefig(f"{out}.{f}", dpi=130)
    plt.close(fig)


def _fmt(r):
    return f"{r // 1000} kb" if r >= 1000 else f"{r} bp"


def _short_names(ch):
    """Short axis labels: drop the common prefix and the version suffix of accessions."""
    s = [str(c) for c in ch]
    if len(s) > 1:
        pre = os.path.commonprefix(s)
        if len(pre) >= 4 and all(len(x) > len(pre) for x in s):
            s = [x[max(0, len(pre) - 2):] for x in s]
    return [x.rsplit(".", 1)[0] if x.rsplit(".", 1)[-1].isdigit() and "." in x else x for x in s]
