"""Measurement-uncertainty engine (GUM law of propagation + Monte Carlo).

* :class:`Input` describes one input quantity: estimate, standard
  uncertainty, distribution and degrees of freedom.
* :class:`Model` wraps a measurement function ``f(**inputs)`` and evaluates
  it with

  - :meth:`Model.gum`: first-order propagation with numerically computed
    sensitivity coefficients, optional correlations, Welch-Satterthwaite
    effective degrees of freedom and a t-based coverage factor
    (JCGM 100:2008, the "GUM"); and
  - :meth:`Model.monte_carlo`: propagation of distributions
    (JCGM 101:2008, "GUM Supplement 1"), including the validation of the
    GUM result against Monte Carlo.

Measurement functions should accept NumPy arrays so Monte Carlo can run
vectorised; scalar-only functions still work through a slower fallback.
"""

from __future__ import annotations

import math
import warnings
from dataclasses import dataclass, field
from typing import Callable, Dict, List, Optional, Sequence, Tuple

import numpy as np
from scipy import stats

_DISTRIBUTIONS = ("normal", "rectangular", "triangular", "u_shaped", "t")


# ---------------------------------------------------------------------------
# Inputs
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class Input:
    """One input quantity of a measurement model."""

    name: str
    value: float
    u: float  # standard uncertainty, same unit as value
    unit: str = ""
    distribution: str = "normal"
    dof: float = math.inf
    description: str = ""
    kind: str = "B"  # "A" (statistical) or "B" (other)

    def __post_init__(self):
        if self.distribution not in _DISTRIBUTIONS:
            raise ValueError(f"distribution must be one of {_DISTRIBUTIONS}")
        if self.u < 0:
            raise ValueError(f"{self.name}: standard uncertainty must be >= 0")
        if self.distribution == "t" and not (self.dof > 2):
            raise ValueError(f"{self.name}: a t distribution needs dof > 2")
        if not self.name.isidentifier():
            raise ValueError(f"{self.name!r} must be a valid Python identifier")

    # -- constructors -------------------------------------------------------

    @classmethod
    def normal(cls, name, value, u, **kw) -> "Input":
        return cls(name, value, u, distribution="normal", **kw)

    @classmethod
    def from_expanded(cls, name, value, U, k=2.0, **kw) -> "Input":
        """From an expanded uncertainty and coverage factor (e.g. a certificate)."""
        return cls(name, value, U / k, distribution="normal", **kw)

    @classmethod
    def from_relative(cls, name, value, rel_u, **kw) -> "Input":
        """From a relative standard uncertainty (fraction, not percent)."""
        return cls(name, value, abs(value) * rel_u, **kw)

    @classmethod
    def rectangular(cls, name, value, half_width, **kw) -> "Input":
        """Uniform between value +/- half_width (resolution, spec limits)."""
        return cls(name, value, half_width / math.sqrt(3.0), distribution="rectangular", **kw)

    @classmethod
    def triangular(cls, name, value, half_width, **kw) -> "Input":
        return cls(name, value, half_width / math.sqrt(6.0), distribution="triangular", **kw)

    @classmethod
    def u_shaped(cls, name, value, half_width, **kw) -> "Input":
        return cls(name, value, half_width / math.sqrt(2.0), distribution="u_shaped", **kw)

    @classmethod
    def from_readings(cls, name, readings: Sequence[float], **kw) -> "Input":
        """Type A evaluation: mean, s/sqrt(n), n-1 degrees of freedom."""
        x = np.asarray(readings, dtype=float)
        n = x.size
        if n < 2:
            raise ValueError("need at least two readings")
        u = float(x.std(ddof=1) / math.sqrt(n))
        dist = "t" if n > 3 else "normal"
        return cls(name, float(x.mean()), u, distribution=dist, dof=n - 1, kind="A", **kw)

    # -- sampling -------------------------------------------------------------

    def sample(self, n: int, rng: np.random.Generator, z: Optional[np.ndarray] = None) -> np.ndarray:
        """Draw ``n`` samples (``z``: pre-correlated standard normals)."""
        v, u = self.value, self.u
        if u == 0:
            return np.full(n, v, dtype=float)
        d = self.distribution
        if d == "normal":
            return v + u * (rng.standard_normal(n) if z is None else z)
        if d == "rectangular":
            a = u * math.sqrt(3.0)
            return rng.uniform(v - a, v + a, n)
        if d == "triangular":
            a = u * math.sqrt(6.0)
            return rng.triangular(v - a, v, v + a, n)
        if d == "u_shaped":
            a = u * math.sqrt(2.0)
            return v + a * np.cos(math.pi * rng.uniform(0.0, 1.0, n))
        if d == "t":  # scaled and shifted t (GUM-S1 6.4.9)
            return v + u * rng.standard_t(self.dof, n)
        raise AssertionError(d)


# ---------------------------------------------------------------------------
# Results
# ---------------------------------------------------------------------------


@dataclass
class BudgetRow:
    name: str
    value: float
    unit: str
    u: float
    distribution: str
    dof: float
    kind: str
    sensitivity: float
    contribution: float  # |c_i| * u_i, in output units
    percent: float  # share of the uncorrelated variance
    description: str = ""


@dataclass
class GUMResult:
    model: str
    output_name: str
    output_unit: str
    y: float
    uc: float
    veff: float
    k: float
    U: float
    coverage: float
    rows: List[BudgetRow]
    correlation_variance: float = 0.0

    @property
    def relative_U_percent(self) -> float:
        return abs(self.U / self.y) * 100.0 if self.y else math.inf

    @property
    def interval(self) -> Tuple[float, float]:
        return self.y - self.U, self.y + self.U

    def dominant(self, n: int = 3) -> List[BudgetRow]:
        return sorted(self.rows, key=lambda r: r.percent, reverse=True)[:n]


@dataclass
class MCResult:
    n: int
    mean: float
    u: float
    coverage: float
    low: float
    high: float
    shortest_low: float
    shortest_high: float
    samples: np.ndarray = field(repr=False)

    @property
    def interval(self) -> Tuple[float, float]:
        return self.low, self.high


@dataclass
class Validation:
    """GUM-S1 section 8 comparison of the GUM interval with Monte Carlo."""

    tolerance: float
    d_low: float
    d_high: float

    @property
    def passed(self) -> bool:
        return self.d_low <= self.tolerance and self.d_high <= self.tolerance


# ---------------------------------------------------------------------------
# Model
# ---------------------------------------------------------------------------


class Model:
    """A measurement model ``y = func(**inputs)``."""

    def __init__(
        self,
        name: str,
        func: Callable[..., float],
        inputs: Sequence[Input],
        *,
        output_name: str = "y",
        output_unit: str = "",
        correlations: Optional[Dict[Tuple[str, str], float]] = None,
        description: str = "",
    ):
        names = [i.name for i in inputs]
        if len(set(names)) != len(names):
            raise ValueError("input names must be unique")
        self.name = name
        self.func = func
        self.inputs: List[Input] = list(inputs)
        self.output_name = output_name
        self.output_unit = output_unit
        self.description = description
        self.correlations: Dict[Tuple[str, str], float] = {}
        for (a, b), r in (correlations or {}).items():
            if a not in names or b not in names:
                raise ValueError(f"correlation refers to unknown input {a!r}/{b!r}")
            if not -1.0 <= r <= 1.0:
                raise ValueError("correlation coefficients must be in [-1, 1]")
            self.correlations[(a, b)] = r

    # -- helpers --------------------------------------------------------------

    def _values(self) -> Dict[str, float]:
        return {i.name: i.value for i in self.inputs}

    def evaluate(self, **overrides) -> float:
        x = self._values()
        x.update(overrides)
        return float(self.func(**x))

    def _corr_matrix(self) -> np.ndarray:
        idx = {inp.name: k for k, inp in enumerate(self.inputs)}
        r = np.eye(len(self.inputs))
        for (a, b), rho in self.correlations.items():
            r[idx[a], idx[b]] = r[idx[b], idx[a]] = rho
        return r

    def sensitivities(self) -> np.ndarray:
        """Central-difference partial derivatives at the input estimates."""
        x0 = self._values()
        c = np.zeros(len(self.inputs))
        for k, inp in enumerate(self.inputs):
            if inp.u == 0:
                continue
            h = inp.u * 1e-3
            xp = dict(x0, **{inp.name: inp.value + h})
            xm = dict(x0, **{inp.name: inp.value - h})
            c[k] = (float(self.func(**xp)) - float(self.func(**xm))) / (2.0 * h)
        return c

    # -- GUM ------------------------------------------------------------------

    def gum(self, coverage: float = 0.95) -> GUMResult:
        y = self.evaluate()
        c = self.sensitivities()
        u = np.array([i.u for i in self.inputs])
        cu = c * u
        cov = self._corr_matrix() * np.outer(u, u)
        var = float(c @ cov @ c)
        var_uncorr = float(np.sum(cu**2))
        uc = math.sqrt(max(var, 0.0))

        denom = sum((cu[k] ** 4) / inp.dof for k, inp in enumerate(self.inputs) if math.isfinite(inp.dof) and cu[k] != 0)
        veff = math.inf if denom == 0 else min(uc**4 / denom, 1e9)
        p = (1.0 + coverage) / 2.0
        k = float(stats.norm.ppf(p)) if not math.isfinite(veff) or veff > 1e6 else float(stats.t.ppf(p, veff))

        rows = [
            BudgetRow(
                name=inp.name,
                value=inp.value,
                unit=inp.unit,
                u=inp.u,
                distribution=inp.distribution,
                dof=inp.dof,
                kind=inp.kind,
                sensitivity=float(c[j]),
                contribution=float(abs(cu[j])),
                percent=float(cu[j] ** 2 / var_uncorr * 100.0) if var_uncorr > 0 else 0.0,
                description=inp.description,
            )
            for j, inp in enumerate(self.inputs)
        ]
        return GUMResult(
            model=self.name,
            output_name=self.output_name,
            output_unit=self.output_unit,
            y=y,
            uc=uc,
            veff=veff,
            k=k,
            U=k * uc,
            coverage=coverage,
            rows=rows,
            correlation_variance=var - var_uncorr,
        )

    # -- Monte Carlo ----------------------------------------------------------

    def _draw(self, n: int, rng: np.random.Generator) -> Dict[str, np.ndarray]:
        z = None
        if self.correlations:
            bad = [a for pair in self.correlations for a in pair if self._by_name(a).distribution != "normal"]
            if bad:
                raise ValueError(f"correlated inputs must be normal in Monte Carlo: {sorted(set(bad))}")
            L = np.linalg.cholesky(self._corr_matrix())
            z = L @ rng.standard_normal((len(self.inputs), n))
        return {inp.name: inp.sample(n, rng, None if z is None else z[k]) for k, inp in enumerate(self.inputs)}

    def _by_name(self, name: str) -> Input:
        return next(i for i in self.inputs if i.name == name)

    def _simulate(self, n: int, rng: np.random.Generator) -> np.ndarray:
        draws = self._draw(n, rng)
        try:
            with np.errstate(all="ignore"):
                y = np.asarray(self.func(**draws), dtype=float)
        except (TypeError, ValueError):
            y = np.empty(0)
        if y.shape != (n,):
            warnings.warn("measurement function is not vectorised; using slow per-sample loop", RuntimeWarning)
            y = np.array([float(self.func(**{k: v[i] for k, v in draws.items()})) for i in range(n)])
        if not np.all(np.isfinite(y)):
            raise FloatingPointError("Monte Carlo produced non-finite outputs; check input ranges")
        return y

    def monte_carlo(
        self,
        n: Optional[int] = None,
        *,
        coverage: float = 0.95,
        seed: Optional[int] = None,
        significant_digits: int = 2,
        stability: float = 0.5,
        max_trials: int = 20_000_000,
    ) -> MCResult:
        """Propagate distributions by Monte Carlo.

        With ``n`` given, run exactly ``n`` trials. With ``n=None`` (default)
        use the adaptive procedure of GUM-S1 7.9: add batches until the
        estimate, standard uncertainty and interval end-points are stable to
        within ``stability`` x half a unit of the ``significant_digits``-th
        digit of u. The default ``stability=0.5`` leaves half of the GUM-S1
        validation tolerance for the model itself, so Monte Carlo noise does
        not decide the validation verdict.
        """
        rng = np.random.default_rng(seed)
        if n is not None:
            return self._summarise(self._simulate(int(n), rng), coverage)

        batch = max(10_000, int(math.ceil(100.0 / (1.0 - coverage))))
        chunks: List[np.ndarray] = []
        stats_h: List[Tuple[float, float, float, float]] = []
        while True:
            y = self._simulate(batch, rng)
            chunks.append(y)
            lo, hi = np.quantile(y, [(1 - coverage) / 2, (1 + coverage) / 2])
            stats_h.append((float(y.mean()), float(y.std(ddof=1)), float(lo), float(hi)))
            h = len(stats_h)
            if h >= 2:
                arr = np.array(stats_h)
                sd = arr.std(axis=0, ddof=1) / math.sqrt(h)
                u_all = float(np.concatenate(chunks).std(ddof=1))
                if u_all == 0:
                    break
                exponent = math.floor(math.log10(u_all)) - significant_digits + 1
                delta = 0.5 * 10.0**exponent
                if np.all(2.0 * sd <= stability * delta):
                    break
            if h * batch >= max_trials:
                warnings.warn("adaptive Monte Carlo reached max_trials before stabilising", RuntimeWarning)
                break
        return self._summarise(np.concatenate(chunks), coverage)

    @staticmethod
    def _summarise(y: np.ndarray, coverage: float) -> MCResult:
        n = y.size
        ys = np.sort(y)
        p = coverage
        low, high = np.quantile(ys, [(1 - p) / 2, (1 + p) / 2])
        q = int(round(p * n))
        widths = ys[q:] - ys[: n - q]
        j = int(np.argmin(widths))
        return MCResult(
            n=n,
            mean=float(y.mean()),
            u=float(y.std(ddof=1)),
            coverage=coverage,
            low=float(low),
            high=float(high),
            shortest_low=float(ys[j]),
            shortest_high=float(ys[j + q]),
            samples=y,
        )

    @staticmethod
    def validate(gum: GUMResult, mc: MCResult, significant_digits: int = 2) -> Validation:
        """Compare GUM and Monte Carlo intervals (GUM-S1, 8.2).

        The tolerance is half a unit of the last significant digit of uc
        written with ``significant_digits`` digits.
        """
        if gum.uc == 0:
            return Validation(0.0, 0.0, 0.0)
        exponent = math.floor(math.log10(abs(gum.uc))) - significant_digits + 1
        tol = 0.5 * 10.0**exponent
        lo, hi = gum.interval
        return Validation(tol, abs(lo - mc.low), abs(hi - mc.high))
