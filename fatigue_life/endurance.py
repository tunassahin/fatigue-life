"""Endurance limit and Marin modifying factors (Shigley's approach).

Units: stresses in MPa, lengths in mm, temperature in degrees Celsius.
All correlations are for steels unless noted.
"""

from __future__ import annotations

import math

# Surface factor ka = a * Sut**b  (Sut in MPa)
SURFACE = {
    "ground": (1.58, -0.085),
    "machined": (4.51, -0.265),   # also cold-drawn
    "cold-drawn": (4.51, -0.265),
    "hot-rolled": (57.7, -0.718),
    "as-forged": (272.0, -0.995),
}

# Load factor kc
LOAD = {"bending": 1.0, "axial": 0.85, "torsion": 0.59}

# Reliability factor ke (normal distribution, 8 % coefficient of variation)
RELIABILITY = {
    0.50: 1.000,
    0.90: 0.897,
    0.95: 0.868,
    0.99: 0.814,
    0.999: 0.753,
    0.9999: 0.702,
    0.99999: 0.659,
    0.999999: 0.620,
}


def rotating_beam_endurance(Sut: float) -> float:
    """Se' for steels: 0.5 Sut up to Sut = 1400 MPa, then a flat 700 MPa."""
    if Sut <= 0:
        raise ValueError("Sut must be positive")
    return 0.5 * Sut if Sut <= 1400.0 else 700.0


def surface_factor(Sut: float, finish: str) -> float:
    try:
        a, b = SURFACE[finish]
    except KeyError:
        raise ValueError(f"unknown surface finish {finish!r}; use one of {sorted(SURFACE)}") from None
    return a * Sut**b


def size_factor(d: float, load: str = "bending") -> float:
    """kb for a round bar in rotating bending or torsion; 1 for axial load.

    d is the diameter in mm (valid 2.79 to 254 mm).
    """
    if load == "axial":
        return 1.0
    if not 2.79 <= d <= 254.0:
        raise ValueError("size factor correlation is valid for 2.79 mm <= d <= 254 mm")
    if d <= 51.0:
        return 1.24 * d**-0.107
    return 1.51 * d**-0.157


def equivalent_diameter_nonrotating(d: float) -> float:
    """Equivalent diameter for a solid round bar in non-rotating bending (de = 0.370 d)."""
    return 0.370 * d


def load_factor(load: str) -> float:
    try:
        return LOAD[load]
    except KeyError:
        raise ValueError(f"unknown load type {load!r}; use one of {sorted(LOAD)}") from None


def temperature_factor(T_celsius: float) -> float:
    """kd from Shigley's polynomial fit (valid 21 to 540 degC)."""
    TF = T_celsius * 9.0 / 5.0 + 32.0
    if not 70.0 <= TF <= 1000.0:
        raise ValueError("temperature factor fit is valid from 21 to 540 degC")
    return (0.975 + 0.432e-3 * TF - 0.115e-5 * TF**2
            + 0.104e-8 * TF**3 - 0.595e-12 * TF**4)


def reliability_factor(R: float) -> float:
    try:
        return RELIABILITY[R]
    except KeyError:
        raise ValueError(f"reliability must be one of {sorted(RELIABILITY)}") from None


def endurance_limit(
    Sut: float,
    *,
    finish: str = "machined",
    d: float | None = None,
    load: str = "bending",
    T_celsius: float | None = None,
    reliability: float = 0.50,
    kf_misc: float = 1.0,
) -> dict:
    """Corrected endurance limit Se = ka kb kc kd ke kf Se'.

    Returns a dict with every factor so the calculation can be checked by hand.
    """
    Se_prime = rotating_beam_endurance(Sut)
    ka = surface_factor(Sut, finish)
    kb = 1.0 if d is None else size_factor(d, load)
    kc = load_factor(load)
    kd = 1.0 if T_celsius is None else temperature_factor(T_celsius)
    ke = reliability_factor(reliability)
    Se = ka * kb * kc * kd * ke * kf_misc * Se_prime
    return {"Se_prime": Se_prime, "ka": ka, "kb": kb, "kc": kc, "kd": kd,
            "ke": ke, "kf": kf_misc, "Se": Se}


def _kpsi(mpa: float) -> float:
    return mpa / 6.894757


def neuber_constant(Sut: float, load: str = "bending") -> float:
    """sqrt(a) in sqrt(mm) for steels, from Shigley's fits (Sut 345 to 1700 MPa).

    Bending/axial and torsion use different fits.
    """
    s = _kpsi(Sut)
    if not 50.0 <= s <= 250.0:
        raise ValueError("Neuber constant fit is valid for 345 MPa <= Sut <= 1700 MPa")
    if load == "torsion":
        sqrt_a_in = 0.190 - 2.51e-3 * s + 1.35e-5 * s**2 - 2.67e-8 * s**3
    else:
        sqrt_a_in = 0.246 - 3.08e-3 * s + 1.51e-5 * s**2 - 2.67e-8 * s**3
    return sqrt_a_in * math.sqrt(25.4)


def notch_sensitivity(Sut: float, r: float, load: str = "bending") -> float:
    """q = 1 / (1 + sqrt(a)/sqrt(r)), notch root radius r in mm."""
    if r <= 0:
        raise ValueError("notch radius must be positive")
    return 1.0 / (1.0 + neuber_constant(Sut, load) / math.sqrt(r))


def fatigue_stress_concentration(Kt: float, q: float) -> float:
    """Kf = 1 + q (Kt - 1)."""
    if Kt < 1 or not 0 <= q <= 1:
        raise ValueError("need Kt >= 1 and 0 <= q <= 1")
    return 1.0 + q * (Kt - 1.0)
