"""Descriptive figures of the contigs of a unit (step 'describe').

One figure per contig (or assembled molecule):
  * genome-wide contact map (chromosomes and contigs);
  * mini matrix: raw contacts between every pair of sequences (chromosomes, mitochondrion, contig)
    divided by the product of their coverages (observed / expected under random mixing:
    C_ij x T / (cov_i x cov_j), cov_i = all contacts of sequence i, T = all contacts), log2;
  * information box: call, model score, copies, signal variance, palindromes, length, GC, circularity...;
  * three trans-contact profiles along the host genome, on the scale of the mini matrix (contacts / product
    of coverages, log2) and with the same y axis: a piece of a chromosome with as many trans contacts as the
    contig, the mitochondrion (whole) and the contig. Dashed lines: level of the chromosomes and of the
    mitochondrion (background), so that nuclear and extra-nuclear sequences are told apart at a glance.
    Super-bins with >= ~25 expected contacts for the contig (coarser blocks for shallower profiles); grey
    band = 95 % Poisson interval of a flat profile at the sequence's own level; peaks = 50-kb windows with
    >= 3x the own level and BH q < 0.001 (z-test of the Pearson residual scaled by the robust dispersion of the
    profile: Hi-C counts are overdispersed), merged, the 3 largest numbered and listed. The own chromosome of
    the chromosome piece is masked (cis contacts).

The data of every contig are gathered in ONE pass over the pixels of the contact map, read by blocks,
so that genomes of several Gb are handled with bounded memory.
"""
import os

import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp

CHUNK = 20_000_000          # pixels read at once
OVERVIEW_MAX_BINS = 1500    # the genome-wide panel is binned to at most this many bins
SMOOTH_BP = 50_000          # smoothing of the profiles (as in classify)
PEAK_FOLD = 3.0             # peaks: >= this times the sequence's own level
PEAK_Q = 1e-3
CEN_WINDOW = 200_000        # centromere pileup: +- this around every centromere
CEN_CORE = 20_000           # centromere enrichment: +- this around the centromere
SELF_MIN_BINS = 6           # end-to-end score: at least this many bins at the resolution of the contig map
EPS = 1e-9


def _group(f, resolution):
    if "resolutions" in f:
        res = sorted(int(r) for r in f["resolutions"])
        r = resolution if resolution in res else min(res, key=lambda x: abs(x - resolution))
        return f["resolutions"][str(r)], r
    return f, int(f.attrs.get("bin-size", resolution))


def smooth_oe(r, w, mask, k):
    """log2 obs/exp, expectation = depth x w, sliding sum over k bins (= classification.features.smooth_oe)."""
    r = np.where(mask, r, 0.0)
    e = r.sum() * w
    ks = np.ones(k)
    rs, es = np.convolve(r, ks, "same"), np.convolve(e, ks, "same")
    return np.where(mask & (es > 0), np.log2((rs + .5) / (es + .5)), np.nan)


class ContactData:
    """Everything the figures need for a set of entities (a contig, or the contigs of a molecule)."""

    def __init__(self, mcool, resolution, chromosomes, mito, entities, seed=0, centromeres=None,
                 self_map_res=None, cen_window=CEN_WINDOW):
        rng = np.random.default_rng(seed)
        self.mcool = mcool
        self.self_map_res = self_map_res
        self.cen_window = cen_window
        with h5py.File(mcool, "r") as f:
            g, self.binsize = _group(f, resolution)
            self.names = np.array([x.decode() if isinstance(x, bytes) else x for x in g["chroms/name"][:]])
            self.lengths = dict(zip(self.names, g["chroms/length"][:].astype(np.int64)))
            off = g["indexes/chrom_offset"][:].astype(np.int64)
            nb = int(off[-1])
            sid = {n: i for i, n in enumerate(self.names)}
            self.extent = {n: (int(off[i]), int(off[i + 1])) for i, n in enumerate(self.names)}
            w = g["bins/weight"][:].astype(float) if "weight" in g["bins"] else np.ones(nb)
            cob = np.repeat(np.arange(len(self.names)), np.diff(off))
            self.chromosomes = [c for c in chromosomes if c in sid]
            self.mito = mito if mito in sid else ""
            self.entities = {e: [m for m in ms if m in sid] for e, ms in entities.items()}
            self.entities = {e: ms for e, ms in self.entities.items() if ms}

            # the central 80 % of one chromosome (drawn at random, weighted by length) is tracked bin by bin:
            # the chromosome piece of each figure is grown from its middle until it has as many trans
            # contacts as the contig
            sizes = {e: max(1, sum(self.extent[m][1] - self.extent[m][0] for m in ms)) for e, ms in self.entities.items()}
            clen = np.array([self.extent[c][1] - self.extent[c][0] for c in self.chromosomes], float)
            tracked = []
            self.region = None
            if len(clen):
                name = self.chromosomes[int(rng.choice(len(clen), p=clen / clen.sum()))]
                lo, hi = self.extent[name]
                m = (hi - lo) // 10
                self.region = (name, lo + m, max(lo + m + 1, hi - m))
                tracked.append(np.arange(*self.region[1:]))
            self.entity_size = sizes
            rows = np.unique(np.concatenate(tracked)) if tracked else np.zeros(0, int)
            ridx = -np.ones(nb, np.int64)
            ridx[rows] = np.arange(len(rows))
            self._ridx = ridx

            factor = max(1, int(np.ceil(nb / OVERVIEW_MAX_BINS)))
            ncoarse = int(np.ceil(nb / factor))
            overview = np.zeros((ncoarse, ncoarse))
            ns = len(self.names)
            S = sp.csr_matrix((ns, ns))
            bincov = np.zeros(nb)
            covall = np.zeros(nb)
            tr_r, tr_c, tr_v = [], [], []
            # every sequence x every host bin (for the summary figures of the experiment)
            hb_all = np.concatenate([np.arange(*self.extent[c]) for c in self.chromosomes]) if self.chromosomes else np.zeros(0, int)
            hidx = -np.ones(nb, np.int64)
            hidx[hb_all] = np.arange(len(hb_all))
            SH = sp.csr_matrix((ns, len(hb_all)))
            npix = g["pixels/count"].shape[0]
            for lo in range(0, npix, CHUNK):
                hi = min(npix, lo + CHUNK)
                b1 = g["pixels/bin1_id"][lo:hi].astype(np.int64)
                b2 = g["pixels/bin2_id"][lo:hi].astype(np.int64)
                c = g["pixels/count"][lo:hi].astype(np.float64)
                S = S + sp.coo_matrix((c, (cob[b1], cob[b2])), shape=(ns, ns)).tocsr()
                nd = b1 != b2
                bincov += np.bincount(b1[nd], c[nd], nb) + np.bincount(b2[nd], c[nd], nb)
                covall += np.bincount(b1, c, nb) + np.bincount(b2[nd], c[nd], nb)
                overview += np.bincount((b1 // factor) * ncoarse + b2 // factor, np.nan_to_num(c * w[b1] * w[b2]),
                                        ncoarse * ncoarse).reshape(ncoarse, ncoarse)
                m1 = ridx[b1] >= 0
                m2 = (ridx[b2] >= 0) & nd
                tr_r += [ridx[b1[m1]], ridx[b2[m2]]]
                tr_c += [b2[m1], b1[m2]]
                tr_v += [c[m1], c[m2]]
                h2 = hidx[b2] >= 0
                h1 = (hidx[b1] >= 0) & nd
                SH = SH + sp.coo_matrix((np.r_[c[h2], c[h1]], (np.r_[cob[b1[h2]], cob[b2[h1]]], np.r_[hidx[b2[h2]], hidx[b1[h1]]])),
                                        shape=(ns, len(hb_all))).tocsr()
        self.SH = SH
        self.overview = overview + overview.T - np.diag(np.diag(overview))
        self.overview_binsize = factor * self.binsize
        S = S.toarray() if ns <= 5000 else S
        self.S = S + S.T - (np.diag(np.diag(S)) if isinstance(S, np.ndarray) else sp.diags(S.diagonal()))
        self.cov = np.asarray(self.S.sum(1)).ravel()          # all contacts of each sequence
        self.total = float(self.cov.sum())
        self.total_pairs = (self.total + float(self.S.diagonal().sum())) / 2      # pairs of the map
        self._sid = sid
        cat = lambda x: np.concatenate(x) if x else np.zeros(0)
        self.R = sp.csr_matrix((cat(tr_v), (cat(tr_r).astype(np.int64), cat(tr_c).astype(np.int64))),
                               shape=(len(rows), nb))
        self.R.sum_duplicates()
        # host bins (chromosomes concatenated), their coverage and mask, as in classify
        self.host_bins = np.concatenate([np.arange(*self.extent[c]) for c in self.chromosomes])
        self.host_chrom = np.concatenate([np.full(self.extent[c][1] - self.extent[c][0], k)
                                          for k, c in enumerate(self.chromosomes)])
        hcov = bincov[self.host_bins]
        med = np.median(hcov[hcov > 0]) if (hcov > 0).any() else 0
        self.hmask = hcov > 0.1 * med
        self.hcov = np.where(self.hmask, hcov, 0.0)
        self.k_smooth = max(1, int(round(SMOOTH_BP / self.binsize)))
        self.covall = covall
        self.covall_host = covall[self.host_bins]
        # centromeres -> index in the host bins (concatenated chromosomes)
        self.centromeres = []
        if centromeres is not None and len(centromeres):
            for c, pos in zip(centromeres["chrom"], centromeres["position"]):
                if c in self.chromosomes:
                    k = self.chromosomes.index(c)
                    idx = np.where(self.host_chrom == k)[0]
                    i = int(pos) // self.binsize
                    if 0 <= i < len(idx):
                        self.centromeres.append((c, k, int(idx[0] + i), int(pos)))
        # reference levels (scale of the mini matrix): chromosomes (each against the other ones) and mitochondrion
        chr_l = [self._level(self._seq_rows([c]), self.cov[self._sid[c]], own_chrom=k)[0]
                 for k, c in enumerate(self.chromosomes)]
        chr_l = [x for x in chr_l if x == x]
        self.chr_level = float(np.median(chr_l)) if chr_l else np.nan
        self.mito_level = self._level(self._seq_rows([self.mito]), self.cov[self._sid[self.mito]])[0] if self.mito else np.nan

    # ------------------------------------------------------------------ mini matrix
    def oe_matrix(self, groups):
        """log2 obs/exp between groups of sequences (list of lists): contacts / product of coverages."""
        idx = [[self._sid[s] for s in g] for g in groups]
        n = len(idx)
        M = np.zeros((n, n))
        cov = np.array([self.cov[i].sum() for i in idx])
        for a in range(n):
            for b in range(a, n):
                blk = self.S[np.ix_(idx[a], idx[b])] if isinstance(self.S, np.ndarray) else self.S[idx[a]][:, idx[b]].toarray()
                M[a, b] = M[b, a] = float(np.sum(blk))
        with np.errstate(divide="ignore", invalid="ignore"):
            oe = M * self.total / np.outer(cov, cov)
            out = np.where(M > 0, np.log2(oe), np.nan)
        np.fill_diagonal(out, np.nan)            # intra-sequence contacts are not shown
        return out

    # ------------------------------------------------------------------ profiles
    def _seq_rows(self, seqs):
        """Contacts of a set of sequences with every host bin."""
        return np.asarray(self.SH[[self._sid[m] for m in seqs]].sum(0)).ravel()

    def _mask(self, own_chrom=None, own_seqs=()):
        mask = self.hmask.copy()
        if own_chrom is not None:
            mask &= self.host_chrom != own_chrom
        for m in own_seqs:          # a contig that is itself a host chromosome: its own bins are cis
            if m in self.chromosomes:
                mask &= self.host_chrom != self.chromosomes.index(m)
        return mask

    def _level(self, r, cov_e, own_chrom=None, own_seqs=()):
        """log2 (contacts x T / (cov_entity x cov_bins)) over all host bins, and the expectation per bin."""
        mask = self._mask(own_chrom, own_seqs)
        e = np.where(mask, cov_e * self.covall_host / self.total, 0.0)
        o = np.where(mask, r, 0.0)
        return (np.log2(o.sum() / e.sum()) if o.sum() > 0 and e.sum() > 0 else np.nan), o, e

    def grid(self, depth, min_exp=25):
        """Super-bins (consecutive host bins of one chromosome) with ~min_exp expected contacts at this depth."""
        n = int(self.hmask.sum()) or 1
        agg = int(np.clip(np.ceil(min_exp * n / max(depth, 1)), 1, 1000))
        g = np.empty(len(self.host_bins), np.int64)
        chrom_of, k = [], 0
        for c in range(len(self.chromosomes)):
            idx = np.where(self.host_chrom == c)[0]
            for a in range(0, len(idx), agg):
                g[idx[a:a + agg]] = k
                chrom_of.append(c)
                k += 1
        return dict(g=g, k=k, agg=agg, chrom_of=np.array(chrom_of))

    def _blocks(self, G, f):
        blk = np.zeros(G["k"], np.int64)
        b = 0
        for c in range(len(self.chromosomes)):
            ii = np.where(G["chrom_of"] == c)[0]
            for a in range(0, len(ii), f):
                blk[ii[a:a + f]] = b
                b += 1
        return blk

    def profile(self, r, cov_e, G, own_chrom=None, own_seqs=(), min_exp=25):
        """Profile on the grid G: y = log2(observed / expected) per super-bin, 95 % Poisson band around the
        own level, peak regions."""
        from scipy import stats
        lvl, o, e = self._level(r, cov_e, own_chrom, own_seqs)
        if lvl != lvl:
            return None
        O = np.bincount(G["g"], o, G["k"])
        E = np.bincount(G["g"], e, G["k"])
        depth = float(O.sum())
        lam0 = E[E > 0] * 2 ** lvl
        med = float(np.median(lam0)) if len(lam0) else 0.0
        # coarser blocks only when the super-bins hold clearly fewer contacts than min_exp at this depth
        fct = 1 if med >= 0.6 * min_exp else int(np.clip(np.ceil(min_exp / max(med, 1e-9)), 1, G["k"]))
        if fct > 1:              # shallow profile: coarser blocks
            blk = self._blocks(G, fct)
            O, E = np.bincount(blk, O)[blk], np.bincount(blk, E)[blk]
        v = E > 0
        lam = E * 2 ** lvl
        y, lo, hi = (np.full(G["k"], np.nan) for _ in range(3))
        with np.errstate(divide="ignore", invalid="ignore"):
            y[v] = np.log2(np.maximum(O[v], 0.5) / E[v])
            lo[v] = np.log2(np.maximum(stats.poisson.ppf(0.025, lam[v]), 0.5) / E[v])
            hi[v] = np.log2(np.maximum(stats.poisson.ppf(0.975, lam[v]), 0.5) / E[v])
        regions = []
        if fct == 1:             # peaks: 50-kb windows (at least one super-bin)
            wf = max(1, int(np.ceil(SMOOTH_BP / (G["agg"] * self.binsize))))
            wb = self._blocks(G, wf)
            Ow, Lw = np.bincount(wb, O), np.bincount(wb, lam)
            ok = Lw > 0
            # Hi-C counts are overdispersed: Pearson residuals scaled by a robust dispersion (MAD), >= 1
            z = np.zeros(len(Ow))
            z[ok] = (Ow[ok] - Lw[ok]) / np.sqrt(Lw[ok])
            phi = max(1.0, (1.4826 * np.median(np.abs(z[ok] - np.median(z[ok])))) ** 2) if ok.sum() > 10 else 1.0
            p = np.ones(len(Ow))
            p[ok] = stats.norm.sf(z[ok] / np.sqrt(phi))
            q = np.ones(len(Ow))
            if ok.any():
                q[ok] = _bh(p[ok])
            hit = (ok & (q < PEAK_Q) & (Ow >= PEAK_FOLD * Lw))[wb]
            for kk in np.where(hit)[0]:
                if regions and regions[-1]["last"] == kk - 1 and G["chrom_of"][kk] == G["chrom_of"][kk - 1]:
                    R = regions[-1]
                    R["last"] = kk
                    R["O"] += O[kk]
                    R["E"] += lam[kk]
                else:
                    regions.append(dict(first=kk, last=kk, O=O[kk], E=lam[kk], chrom=int(G["chrom_of"][kk])))
            for R in regions:
                bins = np.where((G["g"] >= R["first"]) & (G["g"] <= R["last"]))[0]
                c0 = self.extent[self.chromosomes[R["chrom"]]][0]
                R["start"] = int((self.host_bins[bins.min()] - c0) * self.binsize)
                R["end"] = int((self.host_bins[bins.max()] - c0 + 1) * self.binsize)
                R["x0"], R["x1"] = bins.min() * self.binsize / 1e6, (bins.max() + 1) * self.binsize / 1e6
                R["fold"] = R["O"] / R["E"]
                clen = self.lengths[self.chromosomes[R["chrom"]]]
                R["end_of_chrom"] = R["start"] < 100_000 or R["end"] > clen - 100_000
            regions.sort(key=lambda R: -(R["O"] - R["E"]))
        return dict(y=y, lo=lo, hi=hi, level=lvl, depth=int(depth), regions=regions, fct=fct)


    def chromosome_piece(self, depth):
        """Bins of the tracked chromosome region, grown from its middle until >= depth trans contacts."""
        if self.region is None:
            return None
        name, a, b = self.region
        own = self.chromosomes.index(name)
        rows = self._ridx[np.arange(a, b)]
        hb = self.host_bins[self._mask(own)]
        per_bin = np.asarray(self.R[rows][:, hb].sum(1)).ravel()
        mid = len(per_bin) // 2
        lo = hi = mid
        tot = per_bin[mid]
        while tot < depth and (lo > 0 or hi < len(per_bin) - 1):
            if lo > 0:
                lo -= 1
                tot += per_bin[lo]
            if hi < len(per_bin) - 1 and tot < depth:
                hi += 1
                tot += per_bin[hi]
        bins = np.arange(a + lo, a + hi + 1)
        r = np.asarray(self.R[self._ridx[bins]][:, self.host_bins].sum(0)).ravel()
        cov_p = float(self.covall[bins].sum()) if hasattr(self, "covall") else float(r.sum())
        s0 = (a + lo - self.extent[name][0]) * self.binsize
        return dict(r=r, cov=cov_p, own=own, short=tot < depth,
                    label=f"{name}:{s0:,}-{s0 + len(bins) * self.binsize:,}")

    def centromere_pileup(self, r, cov_e, own_chrom=None, own_seqs=()):
        """Contacts with +- cen_window around every centromere (4C-like), on the scale of the profiles.
        Returns offsets (bp), log2 obs/exp per offset (all centromeres), the per-centromere matrix and the
        enrichment of the centromere core (+- CEN_CORE) relative to the sequence's own level, with 95 % bounds."""
        from scipy import stats
        if not self.centromeres:
            return None
        lvl, o, e = self._level(r, cov_e, own_chrom, own_seqs)
        if lvl != lvl:
            return None
        W = max(1, int(round(self.cen_window / self.binsize)))
        core = max(0, int(round(CEN_CORE / self.binsize)))
        offs = np.arange(-W, W + 1)
        O, E, names = [], [], []
        for c, k, i, pos in self.centromeres:
            if own_chrom is not None and k == own_chrom or c in own_seqs:
                continue          # own chromosome: cis contacts
            idx = i + offs
            ok = (idx >= 0) & (idx < len(self.host_bins))
            ok[ok] &= self.host_chrom[idx[ok]] == k
            oo, ee = np.zeros(len(offs)), np.zeros(len(offs))
            oo[ok], ee[ok] = o[idx[ok]], e[idx[ok]]
            O.append(oo)
            E.append(ee)
            names.append(c)
        if not O:
            return None
        O, E = np.array(O), np.array(E)
        so, se = O.sum(0), E.sum(0)
        with np.errstate(divide="ignore", invalid="ignore"):
            y = np.where(se > 0, np.log2(np.maximum(so, 0.5) / se), np.nan)
            per = np.where(E > 0, np.log2((O + 0.5) / E), np.nan)
        cm = np.abs(offs) <= core
        oc, ec = O[:, cm].sum(), E[:, cm].sum() * 2 ** lvl
        lo = stats.chi2.ppf(0.025, 2 * oc) / 2 if oc > 0 else 0.0
        hi = stats.chi2.ppf(0.975, 2 * oc + 2) / 2
        return dict(offsets=offs * self.binsize, y=y, per=per, names=names, level=lvl, contacts=int(oc),
                    enrich=(oc / ec if ec > 0 else np.nan), enrich_lo=(lo / ec if ec > 0 else np.nan),
                    enrich_hi=(hi / ec if ec > 0 else np.nan))

    def self_map(self, ms):
        """Contact map of the sequence(s) at the finest resolution of the .mcool (or self_map_res), and the
        end-to-end (circularity) score: contacts between the two ends (linear distance > 3/4 of the length)
        relative to what a circle of this length would give, i.e. the mean contacts at the same circular
        distance near the diagonal (coverage-normalised; ~1 for a circle, ~0 for a linear molecule)."""
        import cooler
        try:
            rs = [int(x.rsplit("/", 1)[-1]) for x in cooler.fileops.list_coolers(self.mcool) if "/resolutions/" in x]
        except Exception:   # noqa: BLE001
            rs = []
        res = int(self.self_map_res) if self.self_map_res and (not rs or int(self.self_map_res) in rs) else (min(rs) if rs else None)
        if res is None:
            return None
        clr = cooler.Cooler(f"{self.mcool}::/resolutions/{res}")
        ms = [m for m in ms if m in clr.chromnames]
        if not ms:
            return None
        blocks = [[clr.matrix(balance=False).fetch(a, b) for b in ms] for a in ms]
        M = np.block(blocks).astype(float)
        M = np.triu(M) + np.triu(M, 1).T
        n = M.shape[0]
        out = dict(M=M, res=res, edges=np.cumsum([0] + [blocks[i][i].shape[0] for i in range(len(ms))]),
                   members=ms, circ=np.nan, circ_lo=np.nan, circ_hi=np.nan, corner=0)
        if len(ms) == 1 and n >= SELF_MIN_BINS:
            from scipy import stats
            cov = M.sum(1)
            pos = cov[cov > 0]
            valid = cov >= 0.1 * np.median(pos) if len(pos) else np.zeros(n, bool)   # unmappable bins masked
            q = max(1, int(round(n / 4)))
            out["ends_ok"] = bool(valid[:q].mean() >= 0.5 and valid[-q:].mean() >= 0.5)
            if out["ends_ok"]:
                c = np.where(valid, cov / cov[valid].mean(), np.nan)
                N = M / np.outer(c, c)
                ii, jj = np.triu_indices(n, 1)
                d = jj - ii
                v = N[ii, jj]
                okv = np.isfinite(v)
                mean_d = np.array([np.nanmean(v[(d == k) & okv]) if ((d == k) & okv).any() else np.nan for k in range(n)])
                corner = (d >= int(np.ceil(0.75 * n))) & okv
                exp = mean_d[n - d[corner]]
                good = np.isfinite(exp) & (exp > 0)
                if good.sum():
                    obs = v[corner][good].sum()
                    ex = exp[good].sum()
                    raw = M[ii, jj][corner][good].sum()           # counts, for the uncertainty
                    f = obs / raw if raw > 0 else np.nan
                    lo = stats.chi2.ppf(0.025, 2 * raw) / 2 if raw > 0 else 0.0
                    hi = stats.chi2.ppf(0.975, 2 * raw + 2) / 2
                    out.update(circ=obs / ex, circ_lo=(lo * f / ex if raw > 0 else 0.0),
                               circ_hi=(hi * f / ex if raw > 0 else np.nan), corner=int(raw))
        return out

    def entity_data(self, entity):
        ms = self.entities[entity]
        out = {"profiles": {}}
        r = self._seq_rows(ms)
        cov_e = float(sum(self.cov[self._sid[m]] for m in ms))
        ids = [self._sid[m] for m in ms]
        sub = self.S[np.ix_(ids, ids)] if isinstance(self.S, np.ndarray) else self.S[ids][:, ids].toarray()
        # pairs with at least one end on the entity (pairs between two of its contigs counted once)
        out["pairs"] = cov_e - (float(np.asarray(sub).sum()) - float(np.trace(sub))) / 2
        _, o, _ = self._level(r, cov_e, own_seqs=ms)
        G = self.grid(o.sum())
        out["grid"] = G
        prof = self.profile(r, cov_e, G, own_seqs=ms)
        if prof:
            out["profiles"]["contig"] = prof | {"label": entity}
        piece = self.chromosome_piece(o.sum())
        if piece:
            prof = self.profile(piece["r"], piece["cov"], G, own_chrom=piece["own"])
            if prof:
                out["profiles"]["chrom"] = prof | {"label": piece["label"] + (" (whole tracked region: fewer contacts)"
                                                                               if piece["short"] else "")}
        if self.mito:
            prof = self.profile(self._seq_rows([self.mito]), self.cov[self._sid[self.mito]], G)
            if prof:
                out["profiles"]["mito"] = prof | {"label": f"{self.mito}, whole"}
        out["cen"] = {}
        pc = self.centromere_pileup(r, cov_e, own_seqs=ms)
        if pc:
            out["cen"]["contig"] = pc
        if piece:
            pc = self.centromere_pileup(piece["r"], piece["cov"], own_chrom=piece["own"])
            if pc:
                out["cen"]["chrom"] = pc
        if self.mito:
            pc = self.centromere_pileup(self._seq_rows([self.mito]), self.cov[self._sid[self.mito]])
            if pc:
                out["cen"]["mito"] = pc
        try:
            out["self"] = self.self_map(ms)
        except Exception:   # noqa: BLE001
            out["self"] = None
        groups = [[c] for c in self.chromosomes] + ([[self.mito]] if self.mito else []) + [ms]
        out["mini"] = self.oe_matrix(groups)
        out["mini_labels"] = self.chromosomes + ([self.mito] if self.mito else []) + [entity]
        out["length"] = int(sum(self.lengths[m] for m in ms))
        return out


def _bh(p):
    p = np.asarray(p, float)
    n = len(p)
    o = np.argsort(p)
    q = np.empty(n)
    q[o] = np.minimum.accumulate((p[o] * n / np.arange(1, n + 1))[::-1])[::-1]
    return np.minimum(q, 1)


# ---------------------------------------------------------------------- figure
def _fmt(v, digits=3):
    try:
        x = float(v)
    except (TypeError, ValueError):
        return str(v)
    if np.isnan(x):
        return "–"
    if abs(x) >= 1000 and float(x).is_integer() or abs(x) >= 1e4:
        return f"{x:,.0f}"
    return f"{x:.{digits}g}"


def _missing(v):
    return v is None or str(v) in ("", "nan", "None")


def palindrome_text(info):
    if _missing(info.get("palindromes")):
        return ""
    n = int(float(info["palindromes"]))
    txt = f"{n}"
    if not _missing(info.get("palindromes_expected")):
        txt += f" (expected by chance {_fmt(info['palindromes_expected'])})"
    if n and not _missing(info.get("palindrome_mean_len")):
        txt += f", mean length {_fmt(info['palindrome_mean_len'])} bp"
    return txt


def classification_box(info):
    """Lines of the info box describing the classification of a contig."""
    if not info:
        return {}
    out = {}
    if info.get("call"):
        out["Call"] = info["call"]
    try:
        pv = float(info.get("p_hitchhiker"))
        out["Model score (P hitchhiker)"] = "–" if np.isnan(pv) else f"{pv:.4f}"
    except (TypeError, ValueError):
        out["Model score (P hitchhiker)"] = "–"
    if not _missing(info.get("estimated_copies")):
        src = {"wgs": "WGS", "hic": "Hi-C"}.get(str(info.get("copies_source", "")), "")
        txt = f"{_fmt(info['estimated_copies'])}"
        if not _missing(info.get("mito_copies")):      # the mitochondrion, from the Hi-C coverage
            txt += f" (mitochondrion: {_fmt(info['mito_copies'])}" + (" from Hi-C" if src == "WGS" else "") + ")"
        out["Estimated copies"] = txt + (f" — {src} coverage" if src else "")
    loc = str(info.get("localisation", ""))
    if loc and loc != "nan":
        txt = loc
        if not _missing(info.get("organelle_affinity")):
            txt += (f" (organelle affinity {float(info['organelle_affinity']):+.2f} [{float(info['organelle_affinity_lo']):+.2f}; "
                    f"{float(info['organelle_affinity_hi']):+.2f}], 0 = like the chromosomes")
            if not _missing(info.get("bg_excess_rel")):
                txt += f"; above the mitochondrion: {float(info['bg_excess_rel']):.2f} x the chromosomes"
            txt += ")"
        out["Localisation"] = txt
    if not _missing(info.get("signal_variance")):
        out["Signal variance"] = _fmt(info["signal_variance"])
    if not _missing(info.get("effect_size")):
        out["Effect size"] = _fmt(info.get("effect_size"))
    pal = palindrome_text(info)
    if pal:
        out["Palindromes"] = pal
    mol = str(info.get("molecule", ""))
    if info.get("sequence_type") == "molecule" or "," in mol:
        ms = mol.split(",")
        out["Molecule" if info.get("sequence_type") != "molecule" else "Contigs"] = \
            f"{len(ms)} contigs ({', '.join(ms[:3])}{'…' if len(ms) > 3 else ''})"
    if not _missing(info.get("hic_trans_contacts")):
        out["Hi-C trans contacts"] = _fmt(info.get("hic_trans_contacts"))
    if not _missing(info.get("best_host_window")):
        out["Best host window"] = info["best_host_window"]
    if not _missing(info.get("flags")):
        out["Flags"] = str(info["flags"])[:160]
    return out


CEN_COLOR = "#7D3C98"


def centromere_x(D):
    """Positions (Mb) of the centromeres along the concatenated host chromosomes (profiles) and along the whole
    map (overview), at the detected position rather than the start of its bin."""
    bs = D.binsize
    host, full = [], []
    for c, k, i, pos in D.centromeres:
        off = pos - (pos // bs) * bs
        host.append(((i - pos // bs) * bs + pos) / 1e6)
        full.append((int(D.host_bins[i]) * bs + off) / 1e6)
    return np.array(host), np.array(full)


def draw_figure(path, entity, species, D, ed, info, gc_text, circ_text, formats):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import matplotlib.gridspec as gridspec
    import textwrap

    cls = classification_box(info)
    call = cls.pop("Call", "")
    if ed.get("pairs") is not None and D.total_pairs:
        rp = info.get("hic_read_pairs") if info else None
        txt = (f"{int(rp):,} read pairs sequenced, " if not _missing(rp) else "") + f"{int(D.total_pairs):,} pairs in the map"
        txt += f"; this sequence: {int(ed['pairs']):,} pairs = {100 * ed['pairs'] / D.total_pairs:.3g} % of the map"
        if not _missing(rp) and float(rp) > 0:
            txt += f" ({100 * ed['pairs'] / float(rp):.3g} % of the read pairs)"
        cls["Hi-C reads"] = txt
    score = cls.get("Model score (P hitchhiker)", "")
    box = cls | {"Length": f"{ed['length']:,} bp" + (f"  —  GC {gc_text}" if gc_text else ""),
                 "Circularity": circ_text}

    fig = plt.figure(figsize=(18, 16.5))
    outer = gridspec.GridSpec(3, 1, height_ratios=[1.0, 0.95, 0.72], hspace=0.2, left=0.05, right=0.925, top=0.95,
                              bottom=0.075)     # room for the (wrapped) note under the contact map of the sequence
    top = gridspec.GridSpecFromSubplotSpec(1, 3, subplot_spec=outer[0], width_ratios=[1, 1, 1.15], wspace=0.28)
    title = f"{entity} in {species.replace('_', ' ')}"
    if call:
        title += f"  —  {call}" + (f"  (model score {score})" if score not in ("", "–") else "")
    fig.suptitle(title, fontsize=17, fontweight="bold", x=0.05, y=0.985, ha="left")

    # genome-wide map
    ax = fig.add_subplot(top[0])
    m = D.overview
    size = len(m) * D.overview_binsize / 1e6
    with np.errstate(divide="ignore"):
        im = ax.imshow(np.log10(np.where(m > 0, m, np.nan)), cmap="afmhot_r", extent=[0, size, size, 0],
                       interpolation="nearest")
    cen_host, cen_map = centromere_x(D)
    for x in cen_map:       # marks on the edges: lines would hide the centromere spots
        ax.plot([x], [0], marker="v", color=CEN_COLOR, ms=4.5, clip_on=False, zorder=5)
        ax.plot([0], [x], marker=">", color=CEN_COLOR, ms=4.5, clip_on=False, zorder=5)
    ax.set_xlim(0, size)
    ax.set_ylim(size, 0)
    ax.set_title("Hi-C contact map (chromosomes and contigs)" + ("; purple: centromeres" if len(cen_map) else ""),
                 fontsize=11)
    ax.set_xlabel("Mb", fontsize=9)
    ax.set_ylabel("Mb", fontsize=9)
    ax.tick_params(labelsize=8)
    cb = fig.colorbar(im, ax=ax, shrink=0.6, pad=0.02)
    cb.set_label("log10 contacts", fontsize=8)
    cb.ax.tick_params(labelsize=7)

    # mini matrix
    ax = fig.add_subplot(top[1])
    M = ed["mini"]
    im = ax.imshow(M, cmap="viridis", interpolation="nearest")
    labels = ed["mini_labels"]
    fs = 8 if len(labels) <= 20 else 6 if len(labels) <= 40 else 4
    ax.set_xticks(range(len(labels)), labels, rotation=90, fontsize=fs)
    ax.set_yticks(range(len(labels)), labels, fontsize=fs)
    for t in ax.get_xticklabels() + ax.get_yticklabels():
        if t.get_text() == entity:
            t.set_fontweight("bold")
            t.set_color("#C0392B")
    ax.set_title("Contacts / product of coverages", fontsize=11)
    cb = fig.colorbar(im, ax=ax, shrink=0.6, pad=0.02)
    cb.set_label("log2 obs/exp", fontsize=8)
    cb.ax.tick_params(labelsize=7)

    # information box
    ax = fig.add_subplot(top[2])
    ax.axis("off")
    lines = []
    for k, v in box.items():
        lines += textwrap.wrap(f"{k}: {v}", 62, subsequent_indent="      ") or [""]
    ax.text(0.0, 0.98, "\n".join(lines), transform=ax.transAxes, ha="left", va="top", fontsize=10.5,
            linespacing=1.55, family="DejaVu Sans",
            bbox=dict(boxstyle="round,pad=0.8", facecolor="#F5F5F2", edgecolor="#999999", linewidth=1))

    # profiles: chromosome piece, mitochondrion, contig (scale of the mini matrix, same y axis)
    prof = ed["profiles"]
    G = ed["grid"]
    order = [("chrom", "Piece of a chromosome", "#2F6FA3"), ("mito", "Mitochondrion", "#2E8B57"),
             ("contig", entity, "#C0392B")]
    present = [o for o in order if o[0] in prof]
    ref_chr, ref_mito = D.chr_level, D.mito_level
    vals = np.concatenate([prof[k]["y"] for k, _, _ in present] + [np.array([ref_chr, ref_mito])])
    vals = vals[np.isfinite(vals)]
    ylo, yhi = (float(np.percentile(vals, 0.2)) - 0.4, float(np.percentile(vals, 99.9)) + 0.9) if len(vals) else (-3, 3)
    bot = gridspec.GridSpecFromSubplotSpec(len(present), 1, subplot_spec=outer[1], hspace=0.38)
    # super-bin edges in Mb along the concatenated host bins
    first = np.array([np.where(G["g"] == k)[0].min() for k in range(G["k"])])
    x0 = first * D.binsize / 1e6
    xend = len(D.host_bins) * D.binsize / 1e6
    x1 = np.r_[x0[1:], xend]
    xs = np.c_[x0, x1].ravel()
    bounds = (np.where(np.diff(D.host_chrom))[0] + 1) * D.binsize / 1e6
    for j, (k, name, col) in enumerate(present):
        ax = fig.add_subplot(bot[j])
        p = prof[k]
        ax.fill_between(xs, np.repeat(p["lo"], 2), np.repeat(p["hi"], 2), color="#D5D3CC", lw=0, zorder=1)
        ax.plot(xs, np.repeat(p["y"], 2), lw=0.7, color=col, zorder=3)
        ax.axhline(p["level"], color=col, lw=1.6, alpha=0.45, zorder=2)
        for b in bounds:
            ax.axvline(b, color="#CCCCCC", lw=0.4, zorder=0)
        for x in cen_host:
            ax.axvline(x, color=CEN_COLOR, lw=0.9, ls=(0, (4, 2)), alpha=0.85, zorder=2.5)
        for lv, lc, lt in ((ref_chr, "#2F6FA3", "chromosomes"), (ref_mito, "#2E8B57", "mitochondrion\n(background)")):
            if lv == lv:
                ax.axhline(lv, color=lc, ls="--", lw=1.0, zorder=2)
                ax.text(1.004, lv, lt, transform=ax.get_yaxis_transform(), color=lc, fontsize=7.5, va="center")
        for i, R in enumerate(p["regions"]):
            ax.axvspan(R["x0"], R["x1"], color="#F5B041", alpha=0.35, lw=0, zorder=0.5)
            if i < 3:
                ax.text((R["x0"] + R["x1"]) / 2, yhi - 0.08, str(i + 1), fontsize=8, ha="center", va="top",
                        fontweight="bold", color="#7E5109",
                        bbox=dict(boxstyle="circle,pad=0.15", fc="white", ec="#7E5109", lw=0.7))
        ax.set_xlim(0, xend)
        ax.set_ylim(ylo, yhi)
        ax.tick_params(labelsize=8)
        lab = name if k == "contig" else f"{name} ({p['label']})"
        txt = f"{lab}  —  {p['depth']:,} trans contacts  —  level {p['level']:+.2f}"
        if p["fct"] > 1:
            txt += f" (blocks of {p['fct']} super-bins: few contacts)"
        ax.set_title(txt, loc="left", fontsize=9.2, color=col, fontweight="bold", pad=3)
        pk = f"{len(p['regions'])} peak(s)" + ("" if not p["regions"] else ":  " + "   ".join(
            f"{i + 1}. {D.chromosomes[R['chrom']]}:{R['start'] / 1e3:,.0f}-{R['end'] / 1e3:,.0f} kb x{R['fold']:.1f}"
            + (" (chromosome end)" if R["end_of_chrom"] else "") for i, R in enumerate(p["regions"][:3])))
        ax.set_title(pk, loc="right", fontsize=8.2, color="#7E5109", pad=3)
        ax.set_ylabel("log2 contacts /\ncoverage product", fontsize=8.5)
        if j < len(present) - 1:
            ax.set_xticklabels([])
        else:
            ax.set_xlabel(f"host genome (Mb, chromosomes concatenated; super-bins of {G['agg'] * D.binsize / 1e3:,.0f} kb; "
                          f"grey: 95 % Poisson interval of a flat profile at the sequence's level; orange: peaks, "
                          f">= {PEAK_FOLD:g}x the level in 50-kb windows, q < {PEAK_Q:g} allowing for overdispersion"
                          + ("; purple dashes: centromeres" if len(cen_host) else "") + ")", fontsize=8.5)
    draw_bottom_row(fig, outer[2], entity, D, ed)
    for fmt in formats:
        fig.savefig(f"{path}.{fmt}", dpi=200 if fmt == "png" else None)
    plt.close(fig)


def draw_bottom_row(fig, spec, entity, D, ed):
    """Contact map of the sequence (high resolution, circularity) and the centromere pileup (4C-like)."""
    import matplotlib.gridspec as gridspec
    row = gridspec.GridSpecFromSubplotSpec(1, 3, subplot_spec=spec, width_ratios=[0.85, 1.25, 1.0], wspace=0.32)
    # 1. self contact map
    ax = fig.add_subplot(row[0])
    sm = ed.get("self")
    if sm is None or sm["M"].size == 0:
        ax.axis("off")
        ax.text(0.5, 0.5, "contact map of the sequence: not available", ha="center", va="center", fontsize=10)
    else:
        M = sm["M"]
        kb = sm["res"] / 1e3
        ext = M.shape[0] * kb
        with np.errstate(divide="ignore"):
            im = ax.imshow(np.log10(np.where(M > 0, M, np.nan)), cmap="afmhot_r", interpolation="nearest",
                           extent=[0, ext, ext, 0])
        for e in sm["edges"][1:-1]:
            ax.axhline(e * kb, color="#2F6FA3", lw=0.8)
            ax.axvline(e * kb, color="#2F6FA3", lw=0.8)
        res_txt = f"{sm['res']:,} bp" if sm["res"] < 1000 else f"{kb:g} kb"
        ax.set_title(f"Contact map of the sequence ({res_txt} bins, raw)", fontsize=10.5)
        ax.set_xlabel("kb", fontsize=9)
        ax.set_ylabel("kb", fontsize=9)
        ax.tick_params(labelsize=8)
        cb = fig.colorbar(im, ax=ax, shrink=0.75, pad=0.02)
        cb.set_label("log10 contacts", fontsize=8)
        cb.ax.tick_params(labelsize=7)
        if len(sm["members"]) > 1:
            txt = f"{len(sm['members'])} contigs (blue lines): ends of the molecule not defined"
        elif M.shape[0] < SELF_MIN_BINS:
            txt = f"only {M.shape[0]} bins: too short for an end-to-end score at this resolution"
        elif sm["circ"] == sm["circ"]:
            txt = (f"end-to-end contacts: {sm['circ']:.2f} [{sm['circ_lo']:.2f}; {sm['circ_hi']:.2f}] of a circle"
                   f"\n(1 = circle, 0 = linear; corner = {sm['corner']:,} contacts)")
        else:
            txt = ("end-to-end score: not computable — " + ("an end of the sequence is poorly mapped (< 10 % of the "
                   "median coverage over half of its last quarter: repeats?)" if not sm.get("ends_ok", True) else "too few contacts"))
        # wrapped to the width of the panel (a long note ran into the centromere pileup)
        txt = "\n".join(w for line in txt.split("\n") for w in (textwrap_wrap(line, 58) or [""]))
        ax.text(0.0, -0.17, txt, transform=ax.transAxes, fontsize=8.5, va="top", linespacing=1.3)
    # 2. centromere pileup, 3. per centromere
    cen = ed.get("cen") or {}
    ax = fig.add_subplot(row[1])
    if not cen:
        ax.axis("off")
        why = ("no centromere detected (no position of the chromosomes contacted consistently by the other "
               "chromosomes: no Rabl clustering, holocentric chromosomes or too few contacts; see "
               "describe/centromeres.png, or give a BED with --centromeres)") if not D.centromeres else "no contact"
        ax.text(0.5, 0.5, "\n".join(textwrap_wrap(f"Centromere pileup: {why}", 60)), ha="center", va="center", fontsize=10)
        fig.add_subplot(row[2]).axis("off")
        return
    order = [("chrom", "Piece of a chromosome", "#2F6FA3"), ("mito", "Mitochondrion", "#2E8B57"),
             ("contig", entity, "#C0392B")]
    lines = []
    for k, name, col in order:
        if k not in cen:
            continue
        p = cen[k]
        x = p["offsets"] / 1e3
        ax.plot(x, p["y"], color=col, lw=1.6 if k == "contig" else 1.1, label=name if k != "contig" else "contig")
        ax.axhline(p["level"], color=col, lw=0.8, ls=":", alpha=0.8)
        lines.append(f"{'contig' if k == 'contig' else name.lower()}: x{p['enrich']:.2f} "
                     f"[{p['enrich_lo']:.2f}; {p['enrich_hi']:.2f}]")
    ax.axvline(0, color="#888888", lw=0.7, ls="--")
    ax.axvspan(-CEN_CORE / 1e3, CEN_CORE / 1e3, color="#F5B041", alpha=0.18, lw=0)
    n_cen = len(cen.get("contig", next(iter(cen.values())))["names"])
    src = "BED" if any(str(s) == "bed" for s in getattr(D, "cen_sources", [])) else "detected from Hi-C"
    ax.set_title(f"Contacts around the centromeres ({n_cen} centromeres, {src}; 4C-like pileup)", fontsize=10.5)
    ax.set_xlabel("distance to the centromere (kb)", fontsize=9)
    ax.set_ylabel("log2 contacts /\ncoverage product", fontsize=8.5)
    ax.tick_params(labelsize=8)
    ax.legend(fontsize=7.5, loc="upper right", frameon=False)
    ax.text(0.01, 0.03, f"centre (+-{CEN_CORE // 1000} kb) / own level:\n" + "\n".join(lines),
            transform=ax.transAxes, fontsize=8, va="bottom",
            bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="none", alpha=0.85))
    ax = fig.add_subplot(row[2])
    p = cen.get("contig")
    if p is None:
        ax.axis("off")
        return
    per = p["per"] - p["level"]
    v = np.nanpercentile(np.abs(per), 98) if np.isfinite(per).any() else 1
    v = max(v, 0.5)
    x = p["offsets"] / 1e3
    im = ax.imshow(per, aspect="auto", cmap="RdBu_r", vmin=-v, vmax=v, interpolation="nearest",
                   extent=[x[0], x[-1], len(per), 0])
    ax.set_yticks(np.arange(len(per)) + 0.5, p["names"], fontsize=6 if len(per) > 20 else 7.5)
    ax.axvline(0, color="#333333", lw=0.6, ls="--")
    ax.set_title("Contig, per centromere (log2, relative to its level)", fontsize=10.5)
    ax.set_xlabel("distance to the centromere (kb)", fontsize=9)
    ax.tick_params(labelsize=8)
    cb = fig.colorbar(im, ax=ax, shrink=0.75, pad=0.02)
    cb.ax.tick_params(labelsize=7)


def textwrap_wrap(t, n):
    import textwrap
    return textwrap.wrap(t, n)


def plot_mini_overview(D, entities, outdir, formats, max_size=30):
    """Mini_matrices[.k_out_of_n].<fmt>: contacts / product of coverages of every drawn contig with the
    chromosomes and the mitochondrion (one page per max_size contigs)."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    refs = [[c] for c in D.chromosomes] + ([[D.mito]] if D.mito else [])
    rlab = D.chromosomes + ([D.mito] if D.mito else [])
    names = list(entities)
    pages = [names[i:i + max_size] for i in range(0, len(names), max_size)] or [[]]
    for p, page in enumerate(pages, 1):
        M = D.oe_matrix(refs + [D.entities[e] for e in page])[:, :len(refs)]
        lab = rlab + page
        fig, ax = plt.subplots(figsize=(max(6, 0.32 * len(rlab) + 3), max(6, 0.3 * len(lab) + 2)))
        im = ax.imshow(M, cmap="viridis", aspect="auto", interpolation="nearest")
        ax.set_xticks(range(len(rlab)), rlab, rotation=90, fontsize=7)
        ax.set_yticks(range(len(lab)), lab, fontsize=7)
        ax.axhline(len(rlab) - 0.5, color="black", lw=0.8)
        ax.set_title("Contacts / product of coverages (log2 obs/exp)", fontsize=10)
        fig.colorbar(im, ax=ax, shrink=0.5)
        suffix = f".{p}_out_of_{len(pages)}" if len(pages) > 1 else ""
        for fmt in formats:
            fig.savefig(os.path.join(outdir, f"Mini_matrices{suffix}.{fmt}"), dpi=200, bbox_inches="tight")
        plt.close(fig)


CALL_COLORS = {"STRONG_CANDIDATE": "#C0392B", "WEAK_SIGNAL": "#E67E22", "NUCLEAR_UNANCHORED": "#D4AC0D", "QC_FAIL": "#E84393",
               "CENTROMERE_LIKE": "#8E44AD", "OTHER": "#7F8C8D", "CHROMOSOMAL_FRAGMENT": "#2980B9",
               "OTHER_GENOME": "#8D6E63", "NOT_EVALUABLE": "#D0D3D4"}
DEPTH_EQ = 5000


def summary_values(D, infos, seed=0):
    """Per sequence of the experiment: signal variance (all contacts and at DEPTH_EQ contacts) and contacts
    divided by the product of coverages with the chromosomes / the mitochondrion."""
    rng = np.random.default_rng(seed)
    hosts = [D._sid[c] for c in D.chromosomes]
    mito = D._sid[D.mito] if D.mito else None
    host_set = set(hosts) | ({mito} if mito is not None else set())
    contigs = [n for n, r in infos.items() if r.get("sequence_type") != "molecule" and n in D._sid
               and D._sid[n] not in host_set]

    def var(i, own=None):
        r = np.asarray(D.SH[i].todense()).ravel()
        mask = D.hmask.copy()
        if own is not None:
            mask &= D.host_chrom != own
        w = np.where(mask, D.hcov, 0.0)
        r = np.where(mask, r, 0.0)
        if w.sum() == 0 or r.sum() == 0:
            return np.nan, np.nan
        w = w / w.sum()
        v = float(np.nanvar(smooth_oe(r, w, mask, D.k_smooth)[mask]))
        ve = np.nan
        if r.sum() >= DEPTH_EQ:
            ve = float(np.mean([np.nanvar(smooth_oe(rng.binomial(r.astype(np.int64), DEPTH_EQ / r.sum()).astype(float),
                                                    w, mask, D.k_smooth)[mask]) for _ in range(5)]))
        return v, ve

    def oe(a, b):
        blk = D.S[np.ix_(a, b)] if isinstance(D.S, np.ndarray) else D.S[a][:, b].toarray()
        m = float(np.sum(blk))
        return np.log2(m * D.total / (D.cov[a].sum() * D.cov[b].sum())) if m > 0 else np.nan

    V, C = [], []
    for k, i in enumerate(hosts):
        v, ve = var(i, own=k)
        V.append(dict(seq=D.names[i], group="chromosomes", call="", var=v, var_eq=ve))
    if mito is not None:
        v, ve = var(mito)
        V.append(dict(seq=D.mito, group="mitochondrion", call="", var=v, var_eq=ve))
    for n in contigs:
        v, ve = var(D._sid[n])
        V.append(dict(seq=n, group="contigs", call=infos[n].get("call", ""), var=v, var_eq=ve))
    for a in range(len(hosts)):
        for b in range(a + 1, len(hosts)):
            C.append(dict(pair="chromosome - chromosome", seq=f"{D.names[hosts[a]]}-{D.names[hosts[b]]}", call="",
                          oe=oe([hosts[a]], [hosts[b]])))
        if mito is not None:
            C.append(dict(pair="chromosome - mitochondrion", seq=D.names[hosts[a]], call="", oe=oe([hosts[a]], [mito])))
    for n in contigs:
        i = D._sid[n]
        C.append(dict(pair="contig - chromosomes", seq=n, call=infos[n].get("call", ""), oe=oe([i], hosts)))
        if mito is not None:
            C.append(dict(pair="contig - mitochondrion", seq=n, call=infos[n].get("call", ""), oe=oe([i], [mito])))
    return pd.DataFrame(V), pd.DataFrame(C)


def _boxes(ax, groups, df, col, key, colors_fixed, rng):
    """One boxplot per group (median, quartiles, whiskers at 1.5 IQR), with every value as a jittered point on
    top (outliers are not drawn twice)."""
    data = [df[df[key] == g][col].astype(float).values for g in groups]
    data = [d[np.isfinite(d)] for d in data]
    pos = [j + 1 for j, d in enumerate(data) if len(d)]
    if pos:
        bp = ax.boxplot([d for d in data if len(d)], positions=pos, widths=0.55, showfliers=False,
                        patch_artist=True, zorder=2,
                        medianprops=dict(color="#222222", lw=1.6), whiskerprops=dict(color="#555555", lw=1),
                        capprops=dict(color="#555555", lw=1), boxprops=dict(edgecolor="#555555", lw=1))
        for patch in bp["boxes"]:
            patch.set_facecolor("#E9ECEF")
    for j, g in enumerate(groups):
        u = df[(df[key] == g) & np.isfinite(df[col].astype(float))]
        x = j + 1 + rng.uniform(-0.22, 0.22, len(u))
        cols = [CALL_COLORS.get(c, "#7F8C8D") if c else colors_fixed.get(g, "#2F6FA3") for c in u.call]
        big = u.call.isin(["STRONG_CANDIDATE", "WEAK_SIGNAL", "NUCLEAR_UNANCHORED"]).values
        ax.scatter(x[~big], u[col].astype(float).values[~big], s=14, c=[c for c, b in zip(cols, big) if not b],
                   lw=0, alpha=0.75, zorder=3)
        ax.scatter(x[big], u[col].astype(float).values[big], s=55, c=[c for c, b in zip(cols, big) if b],
                   edgecolor="white", lw=0.8, zorder=5)
    ax.set_xticks(range(1, len(groups) + 1), [f"{g}\nn={len(d)}" for g, d in zip(groups, data)], fontsize=9)


def summary_figures(D, infos, outdir, species, formats, logger=None):
    """Signal_variance.<fmt> and Contacts_coverage.<fmt>: chromosomes, mitochondrion and every candidate
    contig of the experiment (coloured by call); signal_variance.tsv / contacts_coverage.tsv."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    V, C = summary_values(D, infos)
    V.to_csv(os.path.join(outdir, "signal_variance.tsv"), sep="\t", index=False)
    C.to_csv(os.path.join(outdir, "contacts_coverage.tsv"), sep="\t", index=False)
    rng = np.random.default_rng(0)
    fixed = {"chromosomes": "#2F6FA3", "mitochondrion": "#2E8B57", "chromosome - chromosome": "#2F6FA3",
             "chromosome - mitochondrion": "#2E8B57"}
    calls = [c for c in CALL_COLORS if c in set(V.call) | set(C.call)]
    legend = [Line2D([], [], marker="o", ls="", color=fixed["chromosomes"], label="chromosome")] + \
             ([Line2D([], [], marker="o", ls="", color=fixed["mitochondrion"], label="mitochondrion")] if D.mito else []) + \
             [Line2D([], [], marker="o", ls="", color=CALL_COLORS[c], label=c) for c in calls]
    sp_name = species.replace("_", " ")

    groups = [g for g in ("chromosomes", "mitochondrion", "contigs") if (V.group == g).any()]
    fig, axes = plt.subplots(1, 2, figsize=(13, 5.2))
    for ax, col, title in ((axes[0], "var", "all contacts"), (axes[1], "var_eq", f"at equal depth ({DEPTH_EQ:,} contacts)")):
        _boxes(ax, groups, V, col, "group", fixed, rng)
        ax.set_yscale("log")
        ax.set_title(f"Signal variance, {title}", fontsize=11)
        ax.set_ylabel("variance of the log2 obs/exp profile")
    fig.legend(handles=legend, loc="center right", fontsize=8.5, frameon=False)
    fig.suptitle(f"{sp_name}: variance of the trans-contact profiles", fontsize=12, x=0.01, ha="left")
    fig.tight_layout(rect=(0, 0, 0.84, 1))
    for fmt in formats:
        fig.savefig(os.path.join(outdir, f"Signal_variance.{fmt}"), dpi=200)
    plt.close(fig)

    pairs = [p for p in ("chromosome - chromosome", "chromosome - mitochondrion", "contig - chromosomes",
                         "contig - mitochondrion") if (C.pair == p).any()]
    fig, ax = plt.subplots(figsize=(12, 5.2))
    _boxes(ax, pairs, C, "oe", "pair", fixed, rng)
    ax.axhline(0, color="#888", lw=0.6, ls="--")
    ax.set_ylabel("log2 (contacts x total / product of coverages)")
    ax.set_title(f"{sp_name}: contacts divided by the product of coverages (0 = random mixing)", fontsize=11, loc="left")
    fig.legend(handles=legend, loc="center right", fontsize=8.5, frameon=False)
    fig.tight_layout(rect=(0, 0, 0.84, 1))
    for fmt in formats:
        fig.savefig(os.path.join(outdir, f"Contacts_coverage.{fmt}"), dpi=200)
    plt.close(fig)
    if logger:
        logger.info(f"[describe] summary figures: Signal_variance, Contacts_coverage ({len(V[V.group == 'contigs'])} contigs)")


def describe_plots(mcool, resolution, chromosomes, mito, contigs, infos, outdir, species, formats=("png",),
                   mini=True, genome_gc=np.nan, logger=None, members=None, centromeres=None, self_map_res=None,
                   cen_window=CEN_WINDOW):
    """Draws <outdir>/<rank>_<contig>.<binning>.summary.<fmt> for every contig / molecule (in the given order)
    and the overview mini matrix; returns the index table of the figures and the contigs not drawn.
    members: {molecule id: [contigs]} for the assembled molecules."""
    members = members or {}
    os.makedirs(outdir, exist_ok=True)
    infos = infos or {}
    entities = {c: list(members.get(c, [c])) for c in contigs}
    D = ContactData(mcool, resolution, chromosomes, mito, entities, centromeres=centromeres,
                    self_map_res=self_map_res, cen_window=cen_window)
    D.cen_sources = list(centromeres["source"]) if centromeres is not None and len(centromeres) else []
    if not D.chromosomes:
        raise ValueError("no host chromosome in the contact map")

    def n_trans(e):
        return float(D._seq_rows(D.entities[e]).sum())

    drawable = [e for e in D.entities if n_trans(e) > 0]
    skipped = [c for c in contigs if c not in drawable]
    if logger and skipped:
        logger.info(f"[describe] {len(skipped)} contig(s) without contact with the chromosomes not drawn")
    if mini and drawable:
        plot_mini_overview(D, drawable, outdir, list(formats))
    if mini:          # once per experiment (first binning): every candidate contig, coloured by call
        summary_figures(D, infos, outdir, species, list(formats), logger)
    rows = []
    for rank, e in enumerate(drawable, 1):
        info = infos.get(e, {})
        ed = D.entity_data(e)
        gc = info.get("gc", "")
        gc_text = "" if _missing(gc) else f"{_fmt(gc, 3)} (genome: {_fmt(genome_gc, 3)})"
        circ = info.get("circular", "")
        circ_txt = {"yes": "yes", "no": "no"}.get(str(circ), str(circ) or "unknown")
        if not _missing(info.get("circular_evidence")):
            circ_txt += f" ({info['circular_evidence']})"
        name = f"{rank:03d}_{e}"
        draw_figure(os.path.join(outdir, f"{name}.{D.binsize}.summary"), e, species, D, ed, info, gc_text, circ_txt,
                    list(formats))
        pc = (ed.get("cen") or {}).get("contig") or {}
        sm = ed.get("self") or {}
        rows.append(dict(rank=rank, contig=e, call=info.get("call", ""), p_hitchhiker=info.get("p_hitchhiker", ""),
                         centromere_enrichment=round(pc["enrich"], 3) if pc else np.nan,
                         centromere_enrichment_lo=round(pc["enrich_lo"], 3) if pc else np.nan,
                         centromere_enrichment_hi=round(pc["enrich_hi"], 3) if pc else np.nan,
                         end_to_end_hic=round(sm["circ"], 3) if sm and sm.get("circ") == sm.get("circ") else np.nan,
                         self_map_resolution=sm.get("res", np.nan) if sm else np.nan,
                         figure=f"{name}.{D.binsize}.summary.{formats[0]}"))
        if logger and rank % 25 == 0:
            logger.info(f"[describe] {rank}/{len(drawable)} figures drawn")
    idx = pd.DataFrame(rows, columns=["rank", "contig", "call", "p_hitchhiker", "centromere_enrichment",
                                      "centromere_enrichment_lo", "centromere_enrichment_hi", "end_to_end_hic",
                                      "self_map_resolution", "figure"])
    idx.to_csv(os.path.join(outdir, "index.tsv"), sep="\t", index=False)
    return idx, skipped
