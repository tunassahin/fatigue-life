"""Fluctuating-stress failure criteria and the S-N curve.

sigma_a: alternating stress, sigma_m: mean stress (MPa). Mean stress is taken as
tensile (>= 0); for compressive mean stress the usual practice is n = Se / sigma_a.
"""

from __future__ import annotations

import math


def _check(sa: float, sm: float) -> None:
    if sa < 0:
        raise ValueError("alternating stress must be >= 0")
    if sa == 0 and sm == 0:
        raise ValueError("no load")


def _compressive_mean(sa: float, Se: float) -> float:
    """n = Se / sigma_a; a purely static compressive stress does not cause fatigue."""
    return Se / sa if sa > 0 else math.inf


def goodman(sa: float, sm: float, Se: float, Sut: float) -> float:
    _check(sa, sm)
    if sm < 0:
        return _compressive_mean(sa, Se)
    return 1.0 / (sa / Se + sm / Sut)


def soderberg(sa: float, sm: float, Se: float, Sy: float) -> float:
    _check(sa, sm)
    if sm < 0:
        return _compressive_mean(sa, Se)
    return 1.0 / (sa / Se + sm / Sy)


def gerber(sa: float, sm: float, Se: float, Sut: float) -> float:
    _check(sa, sm)
    if sm <= 0:
        return _compressive_mean(sa, Se)
    if sa == 0:
        return Sut / sm
    # The textbook form, 0.5 (Sut/sm)^2 (sa/Se) (-1 + sqrt(1 + z^2)), subtracts two nearly
    # equal numbers when the mean stress is small and ends at n = 0. Multiplying by the
    # conjugate gives the same expression without the subtraction.
    z = 2.0 * sm * Se / (Sut * sa)
    return 2.0 * (Se / sa) / (1.0 + math.sqrt(1.0 + z * z))


def asme_elliptic(sa: float, sm: float, Se: float, Sy: float) -> float:
    _check(sa, sm)
    if sm < 0:
        return _compressive_mean(sa, Se)
    return 1.0 / math.sqrt((sa / Se) ** 2 + (sm / Sy) ** 2)


def langer_yield(sa: float, sm: float, Sy: float) -> float:
    """First-cycle yield check: n_y = Sy / (sigma_a + |sigma_m|)."""
    _check(sa, sm)
    return Sy / (sa + abs(sm))


CRITERIA = {"goodman": goodman, "gerber": gerber, "asme-elliptic": asme_elliptic,
            "soderberg": soderberg}


def safety_factor(sa: float, sm: float, *, Se: float, Sut: float, Sy: float,
                  criterion: str = "goodman") -> float:
    if criterion in ("goodman", "gerber"):
        return CRITERIA[criterion](sa, sm, Se, Sut)
    if criterion in ("asme-elliptic", "soderberg"):
        return CRITERIA[criterion](sa, sm, Se, Sy)
    raise ValueError(f"unknown criterion {criterion!r}; use one of {sorted(CRITERIA)}")


def equivalent_reversed_stress(sa: float, sm: float, Sut: float) -> float:
    """Completely reversed stress with the same life (Goodman line through Sut)."""
    if sm >= Sut:
        raise ValueError("mean stress at or above Sut")
    return sa / (1.0 - max(sm, 0.0) / Sut)


class SNCurve:
    """Basquin line S = a N^b between 10^3 and Ne cycles (Shigley's construction).

    The 10^3-cycle strength is f * Sut. If f is not given it is estimated from the
    true fracture strength sigma'_F ~ Sut + 345 MPa, as in Shigley.
    """

    def __init__(self, Sut: float, Se: float, f: float | None = None, Ne: float = 1e6):
        if not 0 < Se < Sut:
            raise ValueError("need 0 < Se < Sut")
        if f is None:
            sigma_F = Sut + 345.0
            b_true = -math.log10(sigma_F / Se) / math.log10(2.0 * Ne)
            f = sigma_F / Sut * (2.0e3) ** b_true
        self.Sut, self.Se, self.f, self.Ne = Sut, Se, f, Ne
        S1000 = f * Sut
        self.b = -math.log10(S1000 / Se) / math.log10(Ne / 1e3)
        self.a = S1000 / (1e3) ** self.b

    def strength(self, N: float) -> float:
        if N < 1e3:
            raise ValueError("Basquin line used here starts at 10^3 cycles")
        if N >= self.Ne:
            return self.Se
        return self.a * N**self.b

    def cycles(self, S_rev: float) -> float:
        """Cycles to failure at a completely reversed stress; inf at or below Se."""
        if S_rev <= self.Se:
            return math.inf
        N = (S_rev / self.a) ** (1.0 / self.b)
        if N < 1e3 * (1.0 - 1e-9):       # rounding at exactly 10^3 cycles is not low-cycle
            raise ValueError("stress is in the low-cycle region (N < 10^3)")
        return max(N, 1e3)
