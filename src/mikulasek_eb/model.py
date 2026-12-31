"""Eclipse profiles, the EBModel light-curve model and the quadratic phase function (Mikulasek 2015, Eqs. 13, 15, 17)."""

from __future__ import annotations


import numpy as np

from .exposure import suggest_grid

# Magnitude to natural logarithm of flux.
MAG_TO_LN = 0.4 * np.log(10.0)
# Faintest and brightest magnitude used in the average in flux.
FLUX_LIMIT_MAG = 25.0
# Terms of the model are kept between calls for at least this many phases. Per eclipse and
# component, the profiles of the last few sets of shape parameters are kept: the current one
# and one for each shape parameter that the solver changes.
MIN_POINTS_TO_KEEP = 1000
PROFILES_TO_KEEP = 4


# ------------------------------------------------------------------ profiles
def _one_minus_pow(u, G):
    """Compute 1 - (1 - u)^G without cancellation for tiny u.

    Args:
        u (ndarray): Values in [0, 1].
        G (float): Exponent (Gamma, dimensionless).

    Returns:
        ndarray: 1 - (1 - u)^G.
    """
    with np.errstate(divide="ignore", invalid="ignore"):
        return -np.expm1(G * np.log1p(-u))


def prof1(phi, D, G, C=0.0, K=0.0):  # Eq. (13) / Table 2 #1, Eq. (14) with K
    """Normalised eclipse profile: Eq. (13) / Table 2 profile 1, optionally Eq. (14).

    F = (1 + C x^2 + K x^4) {1 - [1 - exp(1 - cosh x)]^G}, x = phi / D. The quartic
    term K is the paper's extra parameter for very precise transit data (Eq. 14); K = 0
    gives Eq. (13).

    Args:
        phi (ndarray): Phase offset from the eclipse centre (cycles).
        D (float): Width parameter (cycles).
        G (float): Kurtosis Gamma (dimensionless).
        C (float): Curvature of the bottom (dimensionless).
        K (float): Quartic correction of the bottom (dimensionless).

    Returns:
        ndarray: Profile, 1 at the centre and 0 far from it (multiply by A in mag).
    """
    x = np.clip(phi / D, -60.0, 60.0)
    return (1.0 + C * x**2 + K * x**4) * _one_minus_pow(np.exp(1.0 - np.cosh(x)), G)


def prof2(phi, D, G, C=0.0, K=0.0):  # Table 2 #2 (no C)
    """Normalised eclipse profile: Table 2 profile 2 (the curvature C is ignored).

    Args:
        phi (ndarray): Phase offset from the eclipse centre (cycles).
        D (float): Width parameter (cycles).
        G (float): Kurtosis Gamma (dimensionless).
        C (float): Ignored (profile has no C).
        K (float): Ignored (profile has no K).

    Returns:
        ndarray: Profile, 1 at the centre and 0 far from it (multiply by A in mag).
    """
    return prof1(phi, D, G, 0.0, 0.0)


def prof3(phi, D, G, C=0.0, K=0.0):  # Table 2 #3
    """Normalised eclipse profile: Table 2 profile 3 (Gaussian-based; the curvature C is ignored).

    Args:
        phi (ndarray): Phase offset from the eclipse centre (cycles).
        D (float): Width parameter (cycles).
        G (float): Kurtosis Gamma (dimensionless).
        C (float): Ignored (profile has no C).
        K (float): Ignored (profile has no K).

    Returns:
        ndarray: Profile, 1 at the centre and 0 far from it (multiply by A in mag).
    """
    x = np.clip(phi / D, -60.0, 60.0)
    return _one_minus_pow(np.exp(-0.5 * x**2), G)


def prof4(phi, D, G, C=0.0, K=0.0):  # Table 2 #4: Re[(1-|x|^G)^(3/2)]
    """Normalised eclipse profile: Table 2 profile 4, Re[(1 - |x|^G)^(3/2)] (Andronov type; C is ignored).

    Args:
        phi (ndarray): Phase offset from the eclipse centre (cycles).
        D (float): Width parameter (cycles).
        G (float): Kurtosis Gamma (dimensionless).
        C (float): Ignored (profile has no C).
        K (float): Ignored (profile has no K).

    Returns:
        ndarray: Profile, 1 at the centre and 0 far from it (multiply by A in mag).
    """
    base = 1.0 - np.abs(phi / D) ** G
    return np.where(base > 0.0, np.abs(base) ** 1.5, 0.0)


def prof5(phi, D, G=None, C=0.0, K=0.0):  # Table 2 #5
    """Normalised eclipse profile: Table 2 profile 5, exp(-x^2 / 2), x = phi / D.

    Args:
        phi (ndarray): Phase offset from the eclipse centre (cycles).
        D (float): Width parameter (cycles).
        G (float): Ignored (profile has no Gamma).
        C (float): Ignored (profile has no C).
        K (float): Ignored (profile has no K).

    Returns:
        ndarray: Profile, 1 at the centre and 0 far from it (multiply by A in mag).
    """
    x = np.clip(phi / D, -60.0, 60.0)
    return np.exp(-0.5 * x**2)


def prof6(phi, D, G=None, C=0.0, K=0.0):  # Table 2 #6
    """Normalised eclipse profile: Table 2 profile 6, a triangle of half-width D.

    The paper writes 1/2 - |u| + ||u| - 1/2| with u = phi / (2 D): 1 - |phi| / D inside
    |phi| < D and 0 outside.

    Args:
        phi (ndarray): Phase offset from the eclipse centre (cycles).
        D (float): Half-width of the base (cycles).
        G (float): Ignored (profile has no Gamma).
        C (float): Ignored (profile has no C).
        K (float): Ignored (profile has no K).

    Returns:
        ndarray: Profile, 1 at the centre and 0 outside |phi| >= D (multiply by A in mag).
    """
    u = np.abs(np.asarray(phi, float)) / (2.0 * D)
    return 0.5 - u + np.abs(u - 0.5)


def prof7(phi, D, G=None, C=0.0, K=0.0):  # Table 2 #7
    """Normalised eclipse profile: Table 2 profile 7, exp(1 - cosh x), x = phi / D.

    Args:
        phi (ndarray): Phase offset from the eclipse centre (cycles).
        D (float): Width parameter (cycles).
        G (float): Ignored (profile has no Gamma).
        C (float): Ignored (profile has no C).
        K (float): Ignored (profile has no K).

    Returns:
        ndarray: Profile, 1 at the centre and 0 far from it (multiply by A in mag).
    """
    x = np.clip(phi / D, -60.0, 60.0)
    return np.exp(1.0 - np.cosh(x))


PROFILES = {1: prof1, 2: prof2, 3: prof3, 4: prof4, 5: prof5, 6: prof6, 7: prof7}

# Shape parameters each Table 2 profile uses, besides the amplitude A.
PROFILE_SHAPE = {
    1: ("D", "G", "C"),
    2: ("D", "G"),
    3: ("D", "G"),
    4: ("D", "G"),
    5: ("D",),
    6: ("D",),
    7: ("D",),
}


# ------------------------------------------------------------------ model
class _Terms:
    """Terms of the model at one series of phases, kept for the next call.

    A solver changes one parameter at a time, so most terms are the same as in the call
    before. A term is used again only for exactly equal parameters: the result does not
    change by a single bit.

    Attributes:
        theta (ndarray): Phases (cycles).
    """

    def __init__(self, theta):
        """Start without terms.

        Args:
            theta (ndarray): Phases (cycles); must not be changed afterwards.
        """
        self.theta = theta
        self._phi, self._profiles, self._waves = {}, {}, {}

    def profile(self, k, component, prof, shape):
        """Profile of one eclipse for an amplitude of 1.

        Args:
            k (int): Eclipse (1 or 2).
            component (str): Empty, or ``b`` for the second component.
            prof (callable): Table 2 profile.
            shape (dict): Its shape parameters.

        Returns:
            ndarray: Profile; must not be changed.
        """
        if k not in self._phi:
            offset = self.theta - 0.5 * (k - 1)
            self._phi[k] = offset - np.round(offset)
        stored = self._profiles.setdefault((k, component), {})
        key = tuple(shape.values())
        value = stored.pop(key, None)
        if value is None:
            value = prof(self._phi[k], **shape)
            if len(stored) >= PROFILES_TO_KEEP:
                del stored[next(iter(stored))]  # the one not used for the longest time
        stored[key] = value
        return value

    def wave(self, function, k):
        """Cosine or sine of order ``k`` for an amplitude of 1.

        Args:
            function (callable): ``np.cos`` or ``np.sin``.
            k (int): Order.

        Returns:
            ndarray: Values; must not be changed.
        """
        key = (function.__name__, k)
        if key not in self._waves:
            self._waves[key] = function(2 * np.pi * k * self.theta)
        return self._waves[key]


class EBModel:
    """Phenomenological eclipsing-binary light curve in magnitudes (Mikulasek 2015).

    F(theta) = sum_k A_k prof(phi_k) + sum H_k cos(2 pi k theta) [+ S1 sin(2 pi theta)].

    Parameter dict keys: A1, A2 (mag) and the shape parameters of the profile
    (``PROFILE_SHAPE``: D1, G1, C1 for profile 1; D1, G1 for 2 to 4; D1 for 5 to 7); the
    eclipse 2 shape keys D2, G2, C2 are optional and equal the eclipse 1 values if absent.
    With ``kterm`` (profile 1 only, Eq. 14) K1, and optionally K2, are also required.
    H<k> (mag) for k in ``harmonics``, S1 (mag) if ``ocon``.

    Optional second component per eclipse k (EXTENSION, not in the paper): if the keys
    A<k>b, D<k>b, G<k>b are present, A<k>b * profile(phi; D<k>b, G<k>b, C=0) is added
    to eclipse k. This lets a flat bottom and steep walls coexist; amplitudes may be negative.

    A model keeps terms of its last evaluation to save time. Do not share one object between
    threads.

    Attributes:
        profile (int): Table 2 profile number (1 to 7).
        harmonics (tuple): Orders k of the cosine terms.
        ocon (bool): Whether the O'Connell sine term S1 is included.
        kterm (bool): Whether the Eq. (14) quartic term K is used (profile 1 only).
        exposure_days (float or None): Exposure time (days) over which the flux of the model
            is averaged (EXTENSION, not in the paper); None means instantaneous.
        exposure_grid (int or None): Steps per cycle of the phase grid of that average.
        nsub (int or None): The older average, in magnitudes, over this many samples per
            exposure (midpoint rule); None for the average in flux.
        period_days (float or None): Period (days) that converts the exposure to phase.
            It is fixed during a fit; the fitted period changes it by a negligible relative
            amount (of the order of the relative period change).
    """

    def __init__(
        self,
        profile=1,
        harmonics=(2,),
        ocon=False,
        kterm=False,
        exposure_days=None,
        nsub=None,
        period_days=None,
        exposure_grid=None,
    ):
        """Store the model configuration.

        Args:
            profile (int): Table 2 profile number (1 to 7).
            harmonics (tuple of int): Orders of the cosine terms H_k.
            ocon (bool): Include the O'Connell sine term S1.
            kterm (bool): Use the Eq. (14) quartic term K (profile 1 only).
            exposure_days (float or None): Exposure time (days). If given, the model is
                the mean flux over the exposure (a boxcar of this width in time), which is
                what an integrating detector records. None means instantaneous samples.
            nsub (int or None): Average magnitudes over this many samples per exposure, as
                before 2026-12-30. Needed for solutions fitted that way.
            period_days (float or None): Period (days) used to convert the exposure to
                phase; required with ``exposure_days``.
            exposure_grid (int or None): Even number of phase steps per cycle for the
                average in flux. None is ``exposure.suggest_grid`` for the exposure alone.

        Raises:
            ValueError: If ``profile`` is not 1 to 7, ``kterm`` is used with another
                profile, or the exposure settings are inconsistent.
        """
        if profile not in PROFILES:
            raise ValueError(f"Unknown Table 2 profile {profile!r}; use 1 to 7.")
        if kterm and profile != 1:
            raise ValueError("The K term (Eq. 14) is defined for profile 1 only.")
        self.profile, self.harmonics, self.ocon = profile, tuple(harmonics), ocon
        self.kterm = bool(kterm)
        if exposure_days is None:
            if period_days is not None or exposure_grid is not None:
                raise ValueError(
                    "period_days and exposure_grid are only used together with exposure_days."
                )
        else:
            if not exposure_days > 0:
                raise ValueError(
                    f"exposure_days must be positive, got {exposure_days!r}."
                )
            if period_days is None or not period_days > 0:
                raise ValueError("exposure_days requires a positive period_days.")
            if nsub is not None:
                if exposure_grid is not None:
                    raise ValueError("Give nsub or exposure_grid, not both.")
                if int(nsub) != nsub or nsub < 1:
                    raise ValueError(f"nsub must be a positive integer, got {nsub!r}.")
                nsub = int(nsub)
            else:
                if exposure_grid is None:
                    exposure_grid = suggest_grid(exposure_days / period_days)
                if int(exposure_grid) != exposure_grid or exposure_grid < 2 or exposure_grid % 2:
                    raise ValueError(
                        f"exposure_grid must be a positive even integer, got {exposure_grid!r}."
                    )
                exposure_grid = int(exposure_grid)
        self.exposure_days = exposure_days
        self.nsub = nsub
        self.exposure_grid = exposure_grid
        self.period_days = period_days
        self._table = None  # (parameters, flux on the grid, its running integral)
        self._terms = None  # terms of the last long series of phases

    def intrinsic(self):
        """Copy of the model without exposure integration (the instantaneous profile).

        Returns:
            EBModel: Same profile, harmonics, O'Connell and K settings, no exposure.
        """
        return EBModel(self.profile, self.harmonics, self.ocon, self.kterm)

    def exposure_settings(self):
        """How the exposure is averaged, in the form stored with a solution.

        Returns:
            dict or None: ``{"days", "average": "flux", "grid"}``; ``{"days", "nsub"}`` for
                the older average in magnitudes; None without an exposure.
        """
        if self.exposure_days is None:
            return None
        if self.nsub is not None:
            return dict(days=self.exposure_days, nsub=self.nsub)
        return dict(days=self.exposure_days, average="flux", grid=self.exposure_grid)

    def names(self, shared_shape=True):
        """Names of the template parameters that can be fitted.

        Args:
            shared_shape (bool): If True the two eclipses share the shape parameters of the
                profile; otherwise the eclipse 2 versions are listed as well.

        Returns:
            list of str: Parameter names.
        """
        shape = list(PROFILE_SHAPE[self.profile]) + (["K"] if self.kterm else [])
        n = ["A1", "A2"] + [f"{s}1" for s in shape]
        if not shared_shape:
            n += [f"{s}2" for s in shape]
        n += [f"H{k}" for k in self.harmonics]
        return n + (["S1"] if self.ocon else [])

    def __call__(self, theta, p):
        """Evaluate the model.

        Args:
            theta (ndarray): Phase (cycles), primary at integer values.
            p (dict): Parameters (A in mag, D in cycles, see class docstring).

        Returns:
            ndarray: Magnitude relative to the out-of-eclipse level.
        """
        theta = np.asarray(theta, float)
        if self.exposure_days is None or self.nsub == 1:
            return self._instantaneous(theta, p)
        if self.nsub is None:
            return self._mean_flux(theta, p)
        half = 0.5 * self.exposure_days / self.period_days
        offsets = (2.0 * (np.arange(self.nsub) + 0.5) / self.nsub - 1.0) * half
        total = np.zeros_like(theta)
        for off in offsets:
            total += self._instantaneous(theta + off, p)
        return total / self.nsub

    def _mean_flux(self, theta, p):
        """Magnitude of the mean flux over the exposure centred on each phase.

        The flux is calculated once on a uniform grid of one cycle and integrated with the
        trapezoidal rule. The mean over an exposure is a difference of that running
        integral, with the flux linear between the grid points.

        Args:
            theta (ndarray): Phase (cycles).
            p (dict): Parameters, see the class docstring.

        Returns:
            ndarray: Magnitude relative to the out-of-eclipse level.
        """
        n = self.exposure_grid
        table = self._table
        if table is None or table[0] != p:
            mag = self._instantaneous(np.arange(n + 1) / n, p)
            # The limit only matters for run-away parameters, which would overflow.
            flux = np.exp(-MAG_TO_LN * np.maximum(mag, -FLUX_LIMIT_MAG))
            total = np.concatenate(([0.0], np.cumsum(0.5 * (flux[1:] + flux[:-1])))) / n
            table = self._table = (dict(p), flux, total)
        _, flux, total = table

        def integral(x):
            """Integral of the flux from phase 0 to ``x``."""
            cycle = np.floor(x)
            u = (x - cycle) * n
            i = np.minimum(u.astype(int), n - 1)
            d = u - i
            part = flux[i] * d + 0.5 * (flux[i + 1] - flux[i]) * d * d
            return cycle * total[-1] + total[i] + part / n

        # Whole cycles are removed first: the integral stays small and exact.
        th = theta - np.round(theta)
        half = 0.5 * self.exposure_days / self.period_days
        mean = (integral(th + half) - integral(th - half)) / (2.0 * half)
        return -np.log(np.maximum(mean, np.exp(-MAG_TO_LN * FLUX_LIMIT_MAG))) / MAG_TO_LN

    def _terms_at(self, theta):
        """The stored terms for these phases, or a new empty store.

        Args:
            theta (ndarray): Phase (cycles).

        Returns:
            _Terms: Terms of the model at ``theta``.
        """
        if theta.size < MIN_POINTS_TO_KEEP:
            return _Terms(theta)
        if self._terms is None or not np.array_equal(self._terms.theta, theta):
            self._terms = _Terms(theta.copy())
        return self._terms

    def clear_stored(self):
        """Forget the stored terms and the flux table; they only save time."""
        self._table = self._terms = None

    def __getstate__(self):
        """State for copies and pickles, without the stored arrays.

        Returns:
            dict: Attributes.
        """
        return dict(vars(self), _table=None, _terms=None)

    def _instantaneous(self, theta, p):
        """Evaluate the model at instantaneous phases (no exposure averaging).

        Args:
            theta (ndarray): Phase (cycles).
            p (dict): Parameters, see the class docstring.

        Returns:
            ndarray: Magnitude relative to the out-of-eclipse level.
        """
        prof = PROFILES[self.profile]
        names = PROFILE_SHAPE[self.profile] + (("K",) if self.kterm else ())
        terms = self._terms_at(theta)
        F = np.zeros_like(theta)
        for k in (1, 2):
            shape = {name: p.get(f"{name}{k}", p[f"{name}1"]) for name in names}
            F += p[f"A{k}"] * terms.profile(k, "", prof, shape)
            if f"A{k}b" in p:
                second = dict(D=p[f"D{k}b"], G=p[f"G{k}b"], C=0.0)
                F += p[f"A{k}b"] * terms.profile(k, "b", prof, second)
        for k in self.harmonics:
            F += p[f"H{k}"] * terms.wave(np.cos, k)
        if self.ocon:
            F += p["S1"] * terms.wave(np.sin, 1)
        return F


def phase(t, M0, P0, Pdot=0.0):
    """Quadratic phase function theta(t), Eq. (17).

    Args:
        t (ndarray): Times (days; MJD in the pipeline).
        M0 (float): Reference primary minimum (same time system, days).
        P0 (float): Period at M0 (days).
        Pdot (float): Dimensionless period derivative dP/dt.

    Returns:
        ndarray: Phase in cycles.
    """
    v = (np.asarray(t, float) - M0) / P0
    return v - 0.5 * Pdot * v**2


def predicted_time(E, M0, P0, Pdot=0.0):
    """Predicted time of eclipse number E from the quadratic ephemeris.

    Args:
        E (float or ndarray): Eclipse number (integer primary, n + 0.5 secondary).
        M0 (float): Reference primary minimum (days).
        P0 (float): Period at M0 (days).
        Pdot (float): Dimensionless period derivative.

    Returns:
        float or ndarray: Time of minimum (days, same system as M0).
    """
    return M0 + P0 * E + 0.5 * P0 * Pdot * E**2
