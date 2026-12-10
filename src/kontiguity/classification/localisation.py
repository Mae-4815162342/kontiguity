"""Nuclear or organellar? Contacts with the chromosomes and with the organelles (mitochondrion...).

Scale: the one of the mini matrices of 'describe', contacts / product of coverages,
    level(x -> Y) = log2( C(x, Y) x T / (cov_x x cov_Y) ),   cov = all contacts of a sequence, T = sum of cov.

Two measures, computed for every candidate, every host chromosome (against the other chromosomes) and the
organelle(s), i.e. the sequences typed 'organelle' in the reference:

* background excess  = level(x -> chromosomes) - level(organelle -> chromosomes)
  The contacts of an organelle with the chromosomes are random ligations (background). A nuclear sequence is
  above it. Relative value (bg_excess_rel): 1 = like the chromosomes, 0 = like the organelle. This level
  still depends on the self contacts of x (they are in cov_x), so it is not used alone.

* organelle affinity = [level(x -> organelle) - level(x -> chromosomes)]
                       - median over the chromosomes of the same difference
  cov_x cancels out: independent of the self contacts of x (digestion, copy number). 0 = shares its trans
  contacts between chromosomes and organelle like the chromosomes do; > 0 = closer to the organelle.
  Separation = - median of the chromosomes' difference (how far the chromosomes are from the organelle).
  localisation:  nuclear          upper 95 % bound of the affinity <  separation / 2
                 organelle-like   lower 95 % bound                 >  separation / 2
                 undetermined     otherwise, or separation < min_separation (organelle hardly separated)
                 no organelle     no organelle sequence in the map
The 95 % bounds: Clopper-Pearson interval of the share of the organelle among the trans contacts of x
with organelle + chromosomes (few contacts -> wide interval -> undetermined).
"""
import numpy as np
from scipy import stats

MIN_SEPARATION = 0.5


class Localisation:
    def __init__(self, S, names, host_mask, organelles, min_separation=MIN_SEPARATION):
        """S: symmetric sequence x sequence contact matrix (scipy sparse or dense, diagonal = self contacts)."""
        S = S.tocsr() if hasattr(S, "tocsr") else np.asarray(S)
        self.S = S
        self.names = list(names)
        self.idx = {n: i for i, n in enumerate(self.names)}
        self.cov = np.asarray(S.sum(1)).ravel().astype(float)
        self.total = float(self.cov.sum())
        self.host = np.where(np.asarray(host_mask))[0]
        self.org = np.array([self.idx[o] for o in organelles if o in self.idx], int)
        self.organelles = [self.names[i] for i in self.org]
        self.min_separation = min_separation
        # references: chromosomes (each against the other ones) and the organelle(s)
        chr_lvl, chr_diff = [], []
        for h in self.host:
            r = self._raw([h])
            if r["c_chr"] > 0:
                chr_lvl.append(r["lvl_chr"])
                if len(self.org):
                    chr_diff.append(r["diff"])
        self.chr_level = float(np.median(chr_lvl)) if chr_lvl else np.nan
        self.chr_diff = float(np.median(chr_diff)) if chr_diff else np.nan
        self.org_level = self._raw(list(self.org))["lvl_chr"] if len(self.org) else np.nan
        self.separation = -self.chr_diff if self.chr_diff == self.chr_diff else np.nan

    def _block(self, a, b):
        if not len(a) or not len(b):
            return 0.0
        S = self.S
        blk = S[a][:, b] if hasattr(S, "tocsr") else S[np.ix_(a, b)]
        return float(blk.sum())

    def _raw(self, ii):
        ii = [int(i) for i in ii]
        own = set(ii)
        host = [h for h in self.host if h not in own]
        org = [o for o in self.org if o not in own]
        cov_x = self.cov[ii].sum()
        cov_h = self.cov[host].sum()
        c_chr = self._block(ii, host)
        out = dict(c_chr=c_chr, cov_x=cov_x,
                   lvl_chr=np.log2(c_chr * self.total / (cov_x * cov_h)) if c_chr > 0 and cov_x > 0 else np.nan)
        if org:
            cov_o = self.cov[org].sum()
            c_org = self._block(ii, org)
            out.update(c_org=c_org, cov_o=cov_o)
            if c_chr > 0:
                out["diff"] = np.log2((c_org + 0.5) / cov_o) - np.log2(c_chr / cov_h)
        return out

    def measure(self, seqs):
        """Columns of the report for one sequence or the contigs of a molecule."""
        ii = [self.idx[s] for s in seqs if s in self.idx]
        nan = np.nan
        out = dict(level_chromosomes=nan, bg_excess=nan, bg_excess_rel=nan, organelle_affinity=nan,
                   organelle_affinity_lo=nan, organelle_affinity_hi=nan, organelle_contacts=nan,
                   localisation="no organelle" if not len(self.org) else "undetermined")
        if not ii:
            return out
        if set(ii) & set(self.org.tolist()):
            out["localisation"] = "organelle (reference)"
            return out
        r = self._raw(ii)
        out["level_chromosomes"] = r["lvl_chr"]
        if not len(self.org):
            return out
        out["organelle_contacts"] = r["c_org"]
        if r["lvl_chr"] == r["lvl_chr"] and self.org_level == self.org_level:
            out["bg_excess"] = r["lvl_chr"] - self.org_level
            span = self.chr_level - self.org_level
            if span == span and span > 0:
                out["bg_excess_rel"] = out["bg_excess"] / span
        if "diff" not in r or self.chr_diff != self.chr_diff:
            return out
        # given the n = c_org + c_chr trans contacts of x with organelle + chromosomes, c_org ~ Binomial(n, pi):
        # affinity = log2(pi / (1 - pi)) - log2(cov_o / cov_h) - chr_diff, bounds from Clopper-Pearson
        k, n = r["c_org"], r["c_org"] + r["c_chr"]
        cov_h = self.cov[[h for h in self.host if h not in set(ii)]].sum()
        off = np.log2(r["cov_o"] / cov_h) + self.chr_diff
        logit = lambda p: np.log2(p / (1 - p)) if 0 < p < 1 else (-np.inf if p <= 0 else np.inf)
        aff = logit((k + 0.5) / (n + 1)) - off
        plo = stats.beta.ppf(0.025, k, n - k + 1) if k > 0 else 0.0
        phi = stats.beta.ppf(0.975, k + 1, n - k) if k < n else 1.0
        lo, hi = logit(plo) - off, logit(phi) - off
        out.update(organelle_affinity=aff, organelle_affinity_lo=lo, organelle_affinity_hi=hi)
        sep = self.separation
        if sep == sep and sep >= self.min_separation:
            if hi < sep / 2:
                out["localisation"] = "nuclear"
            elif lo > sep / 2:
                out["localisation"] = "organelle-like"
        return out

    def summary(self):
        return dict(organelles=self.organelles, chromosome_level=self.chr_level, organelle_level=self.org_level,
                    separation=self.separation)
