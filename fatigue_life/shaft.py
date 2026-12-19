"""Shaft design for fatigue: DE-Goodman and DE-ASME-elliptic (Shigley ch. 7).

Moments and torques in N*mm, stresses in MPa, diameters in mm. Kf and Kfs are the
fatigue stress-concentration factors for bending and torsion.
"""

from __future__ import annotations

import math


def _groups(Ma, Ta, Mm, Tm, Kf, Kfs, Kfm, Kfsm):
    Kfm = Kf if Kfm is None else Kfm
    Kfsm = Kfs if Kfsm is None else Kfsm
    A = math.sqrt(4 * (Kf * Ma) ** 2 + 3 * (Kfs * Ta) ** 2)
    B = math.sqrt(4 * (Kfm * Mm) ** 2 + 3 * (Kfsm * Tm) ** 2)
    return A, B


def de_goodman_diameter(*, n, Se, Sut, Ma=0.0, Ta=0.0, Mm=0.0, Tm=0.0,
                        Kf=1.0, Kfs=1.0, Kfm=None, Kfsm=None) -> float:
    """Minimum diameter for a design factor n (distortion energy + Goodman)."""
    A, B = _groups(Ma, Ta, Mm, Tm, Kf, Kfs, Kfm, Kfsm)
    if A == 0 and B == 0:
        raise ValueError("no load")
    return (16.0 * n / math.pi * (A / Se + B / Sut)) ** (1.0 / 3.0)


def de_goodman_safety(*, d, Se, Sut, Ma=0.0, Ta=0.0, Mm=0.0, Tm=0.0,
                      Kf=1.0, Kfs=1.0, Kfm=None, Kfsm=None) -> float:
    A, B = _groups(Ma, Ta, Mm, Tm, Kf, Kfs, Kfm, Kfsm)
    return 1.0 / (16.0 / (math.pi * d**3) * (A / Se + B / Sut))


def de_asme_diameter(*, n, Se, Sy, Ma=0.0, Ta=0.0, Mm=0.0, Tm=0.0,
                     Kf=1.0, Kfs=1.0, Kfm=None, Kfsm=None) -> float:
    """Minimum diameter, distortion energy + ASME elliptic."""
    Kfm = Kf if Kfm is None else Kfm
    Kfsm = Kfs if Kfsm is None else Kfsm
    s = (4 * (Kf * Ma / Se) ** 2 + 3 * (Kfs * Ta / Se) ** 2
         + 4 * (Kfm * Mm / Sy) ** 2 + 3 * (Kfsm * Tm / Sy) ** 2)
    if s == 0:
        raise ValueError("no load")
    return (16.0 * n / math.pi * math.sqrt(s)) ** (1.0 / 3.0)


def von_mises_stresses(*, d, Ma=0.0, Ta=0.0, Mm=0.0, Tm=0.0,
                       Kf=1.0, Kfs=1.0, Kfm=None, Kfsm=None) -> tuple[float, float]:
    """Alternating and mean von Mises stresses at the surface of a solid round shaft."""
    A, B = _groups(Ma, Ta, Mm, Tm, Kf, Kfs, Kfm, Kfsm)
    k = 16.0 / (math.pi * d**3)
    # sigma' = sqrt(sigma^2 + 3 tau^2) with sigma = 32M/(pi d^3), tau = 16T/(pi d^3)
    return k * A, k * B
