"""Reference-only inference for the local frequency shared by independent founders."""
from dataclasses import dataclass
from functools import lru_cache
from math import ceil, comb, log2

import numpy as np

from ..reference import ReferenceCounts


def _freeze(*arrays):
    for a in arrays:
        a.flags.writeable = False


def _scalar(value, label):
    if (isinstance(value, (bool, np.bool_)) or not isinstance(value, (int, float, np.integer, np.floating))
            or not np.isfinite(value)):
        raise ValueError(f"Expected a finite {label}")
    return float(value)


@dataclass(frozen=True, eq=False)
class Prior:
    """Discrete prior for the true cohort frequency. Weights include quadrature widths."""
    frequency: np.ndarray
    weight: np.ndarray

    def __post_init__(self):
        q, w = (np.array(a, dtype=float, copy=True) for a in (self.frequency, self.weight))
        if (q.ndim != 1 or not q.size or w.shape != q.shape
                or not np.isfinite(q).all() or np.any((q < 0) | (q > 1))
                or not np.isfinite(w).all() or np.any(w < 0) or not np.any(w > 0)):
            raise ValueError("Expected frequencies in [0, 1] and nonnegative prior weights with positive mass")
        q, w = q[w > 0], w[w > 0]
        w /= w.max()
        w /= w.sum()
        _freeze(q, w)
        object.__setattr__(self, "frequency", q)
        object.__setattr__(self, "weight", w)


def jeffreys_prior(panels=20, *, reference_error=0.):
    """Integrate Beta(1/2, 1/2) in the uniform angle theta, where q = sin(theta)^2."""
    if type(panels) is not int or panels < 1:
        raise ValueError("Expected a positive integer number of quadrature panels")
    e = _scalar(reference_error, "reference error")
    if not 0 <= e < .5:
        raise ValueError("Require 0 <= reference_error < 0.5")
    # Half counts can give a sharp bend near theta = sqrt(e) or its
    # reflection. At e = 0 the half powers become smooth sine and cosine.
    width = np.pi / (2 * panels)
    depth = max(0, ceil(log2(width) - .5 * log2(max(e, np.finfo(float).eps)))) if e else 0
    return _quadrature(panels, depth)


@lru_cache(maxsize=8)
def _quadrature(panels, depth):
    extra = .5**np.arange(1, depth + 1)
    edges = np.unique(np.r_[np.arange(panels + 1), extra, panels - extra])
    widths = np.diff(edges)
    x, w = np.polynomial.legendre.leggauss(16)
    theta = (edges[:-1, None] + widths[:, None] * (x + 1) / 2) * (np.pi / (2 * panels))
    return Prior(np.sin(theta.ravel())**2, (widths[:, None] * w).ravel())


@dataclass(frozen=True)
class FrequencyModel:
    """Explicit experimental settings for integrated sites. No parameters are fitted here."""
    error: float = .02
    reference_error: float | None = None
    drift: float = 0.
    prior: Prior | None = None
    log_cap: float | None = None

    def __post_init__(self):
        e = _scalar(self.error, "observation error")
        r = e if self.reference_error is None else _scalar(self.reference_error, "reference error")
        if not 0 < e < .5 or not 0 <= r < .5:
            raise ValueError("Require 0 < error < 0.5 and 0 <= reference_error < 0.5")
        if e**3 < np.finfo(float).tiny:
            raise ValueError("Observation error too small to represent a three-person likelihood")
        if not 0 <= _scalar(self.drift, "drift") < 1:
            raise ValueError("Require 0 <= drift < 1")
        if self.prior is not None and not isinstance(self.prior, Prior):
            raise ValueError("Expected a Prior")
        if self.log_cap is not None and _scalar(self.log_cap, "log cap") <= 0:
            raise ValueError("Expected a positive log cap")


@dataclass(frozen=True, eq=False)
class Reference:
    """Reusable marker-aligned distributions, including the pilot eligibility mask."""
    mode: str
    model: FrequencyModel | None
    common: np.ndarray
    eligible: np.ndarray
    integrated: np.ndarray
    error: np.ndarray
    mean: np.ndarray
    variance: np.ndarray
    moments: np.ndarray


def _powers(q, drift):
    """E[p^j (1-p)^(7-j) | q], with p the local frequency, j = 0..7.

    Use scaled rising factorials to include zero drift and both boundaries.
    The seventh draw stands for the child's other parent.
    """
    step = drift * np.arange(7)
    base = 1. - drift
    def products(x):
        factors = x[:, None] * base + step
        return np.column_stack((np.ones(len(q)), np.cumprod(factors, axis=1)))
    return products(q) * products(1 - q)[:, ::-1] / np.prod(base + step)


def _pair_moments(values):
    """Marginalize five draws to get E[(1-p)^2], E[p(1-p)] and E[p^2]."""
    weights = [comb(5, i) for i in range(6)]
    return values[:, :6] @ weights, values[:, 1:7] @ weights, values[:, 2:] @ weights


def _integrate(k, n, model):
    """Calculate the frequency integral just once per distinct reference count pair."""
    # In angle coordinates the width of a typical peak shrinks as 1/sqrt(n).
    e = float(model.error if model.reference_error is None else model.reference_error)
    prior = model.prior or jeffreys_prior(max(20, ceil(.625 * np.sqrt(n.max()))), reference_error=e)
    q = prior.frequency
    f = e + (1 - 2*e) * q
    basis = _powers(q, float(model.drift))
    # Integer totals and half draws each fit in 32 bits. Sort a scalar
    # key instead of sorting a record array once per family window.
    key = (n << 32) | (2*k).astype(np.int64)
    _, index, inverse = np.unique(key, return_index=True, return_inverse=True)
    pairs = np.column_stack((k[index], n[index] - k[index]))
    result = np.empty((len(index), 8))
    # For zero reference error a discrete prior may put mass at 0 or 1.
    # Zero counts have likelihood one even when this allele is impossible.
    with np.errstate(divide="ignore"):
        logs = np.log(np.stack((f, e + (1 - 2*e) * (1 - q))))
        log_prior = np.log(prior.weight)
    impossible = np.isneginf(logs)
    logs[impossible] = 0.
    batch = max(1, 65536 // len(q))
    for start in range(0, len(pairs), batch):
        window = slice(start, start + batch)
        logw = pairs[window] @ logs
        logw += log_prior
        for counts, zero in zip(pairs[window].T, impossible):
            if zero.any():
                logw[np.ix_(counts > 0, zero)] = -np.inf
        peak = logw.max(axis=1, keepdims=True)
        if not np.isfinite(peak).all():
            raise ValueError("No prior mass is compatible with the reference counts")
        with np.errstate(under="ignore"):
            logw -= peak
            np.exp(logw, out=logw)
        result[window] = (logw @ basis) / logw.sum(axis=1, keepdims=True)
    return result[inverse.ravel()]


def _counts(counts, observed):
    if observed is None:
        if not isinstance(counts, ReferenceCounts):
            raise ValueError("Supply reference_counts or first-allele counts and profile totals")
        arrays = [np.asarray(a) for a in counts]
        if any(a.shape != arrays[0].shape or a.dtype.kind not in "iu"
               or np.any(a < 0) or np.any(a > 2**31-1) for a in arrays):
            raise ValueError("Expected aligned, nonnegative integer reference counts")
        data = ReferenceCounts(*(a.astype(np.int64, copy=False) for a in arrays))
        k, n = data.first, data.observed
    else:
        k, n = np.asarray(counts), np.asarray(observed)
    if (n.ndim != 1 or not n.size or n.dtype.kind not in "iu" or np.any(n < 0)
            or np.any(n > 2**31-1) or k.shape != n.shape or k.dtype.kind not in "iuf"
            or not np.isfinite(k).all() or np.any(k < 0) or np.any(k > n)):
        raise ValueError("Expected first-allele counts between zero and the observed profile totals")
    k = k.astype(float, copy=False)
    if np.any(2*k != np.floor(2*k)):
        raise ValueError("Expected counts in half-draw increments")
    return k, n.astype(np.int64, copy=False)


def prepare(counts, observed=None, *, mode="pilot", model=None, include_uniform=False):
    """Prepare a reference once for repeated donor fits or synthetic trials.

    pilot uses the original 5% to 95% screen and fixed 2% correction.
    extend retains pilot calculations on common sites and integrates the rest.
    integrated uses the frequency model on all eligible sites. All three
    require ten observed outside profiles. Uniform sites need explicit opt-in.
    """
    k, n = _counts(counts, observed)
    if type(include_uniform) is not bool or mode not in ("pilot", "extend", "integrated"):
        raise ValueError("Expected pilot, extend or integrated mode and boolean include_uniform")
    if mode == "pilot":
        if model is not None or include_uniform:
            raise ValueError("Pilot settings are fixed")
    elif not isinstance(model, FrequencyModel):
        raise ValueError("Supply a FrequencyModel for experimental modes")

    f = (k + .5) / (n + 1)
    common = (n >= 10) & (f >= .05) & (f <= .95)
    variable = (k > 0) & (k < n)
    eligible = common.copy() if mode == "pilot" else (n >= 10) & (variable | include_uniform)
    integrated = eligible & ((mode == "integrated") | ~common)
    point = eligible & ~integrated
    moments = np.full((len(n), 8), np.nan)
    error = np.full(len(n), np.nan)
    mean, variance = error.copy(), error.copy()
    mean[point] = (f[point] - .02) / .96
    variance[point] = 0.
    error[point] = .02
    moments[point] = _powers(mean[point], 0.)
    if integrated.any():
        error[integrated] = model.error
        values = _integrate(k[integrated], n[integrated], model)
        moments[integrated] = values
        # This determinant equals Var[p] and avoids subtracting two
        # nearly unit quantities when the first allele is close to fixed.
        zero, mixed, two = _pair_moments(values)
        mean[integrated] = np.clip(two + mixed, 0., 1.)
        variance[integrated] = np.maximum(0., two * zero - mixed**2)
    _freeze(common, eligible, integrated, error, mean, variance, moments)
    return Reference(mode, model, common, eligible, integrated, error, mean, variance, moments)
