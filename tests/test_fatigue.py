import math

import numpy as np
import pytest

import fatigue_life as fl
from fatigue_life import endurance as en
from fatigue_life.criteria import SNCurve

rel = pytest.approx


# ---------- endurance limit and Marin factors ----------

def test_rotating_beam_endurance_has_the_1400_MPa_knee():
    assert fl.rotating_beam_endurance(600) == 300
    assert fl.rotating_beam_endurance(1400) == 700
    assert fl.rotating_beam_endurance(2000) == 700


def test_surface_factor_ordering_and_value():
    Sut = 520.0
    ka = {f: fl.surface_factor(Sut, f) for f in ("ground", "machined", "hot-rolled", "as-forged")}
    assert ka["ground"] > ka["machined"] > ka["hot-rolled"] > ka["as-forged"]
    assert ka["machined"] == rel(4.51 * 520 ** -0.265)
    assert ka["machined"] == rel(0.860, abs=1e-3)


def test_size_factor_is_continuous_at_51_mm_and_axial_is_one():
    assert fl.size_factor(51.0) == rel(1.51 * 51.0 ** -0.157, rel=5e-3)
    assert fl.size_factor(7.62) == rel(1.0, abs=3e-3)          # the 0.3 in reference specimen
    assert fl.size_factor(30, "axial") == 1.0
    with pytest.raises(ValueError):
        fl.size_factor(300)


def test_temperature_factor_is_one_at_room_temperature():
    assert en.temperature_factor(20.0 + 1.2) == rel(1.0, abs=2e-3)


def test_endurance_limit_multiplies_all_factors():
    r = fl.endurance_limit(690, finish="machined", d=32, load="bending", reliability=0.99)
    prod = r["ka"] * r["kb"] * r["kc"] * r["kd"] * r["ke"] * r["kf"] * r["Se_prime"]
    assert r["Se"] == rel(prod)
    assert r["ke"] == 0.814 and r["Se_prime"] == 345


def test_neuber_constant_matches_the_inch_fit():
    # Sut = 100 kpsi: sqrt(a) = 0.246 - 0.308 + 0.151 - 0.0267 = 0.0623 sqrt(in)
    sqrt_a_in = 0.246 - 3.08e-3 * 100 + 1.51e-5 * 100**2 - 2.67e-8 * 100**3
    assert en.neuber_constant(100 * 6.894757) == rel(sqrt_a_in * math.sqrt(25.4))


def test_notch_sensitivity_limits():
    q_sharp = fl.notch_sensitivity(690, 0.05)
    q_blunt = fl.notch_sensitivity(690, 50.0)
    assert 0 < q_sharp < q_blunt < 1
    assert fl.notch_sensitivity(1200, 2) > fl.notch_sensitivity(500, 2)   # stronger steel: more sensitive
    assert fl.notch_sensitivity(690, 2, "torsion") > fl.notch_sensitivity(690, 2, "bending")
    assert fl.fatigue_stress_concentration(2.0, 0.0) == 1.0
    assert fl.fatigue_stress_concentration(2.0, 1.0) == 2.0


# ---------- fluctuating-stress criteria ----------

Se, Sut, Sy = 250.0, 600.0, 450.0


def test_all_criteria_agree_for_fully_reversed_stress():
    for c in ("goodman", "gerber", "asme-elliptic", "soderberg"):
        assert fl.safety_factor(100, 0, Se=Se, Sut=Sut, Sy=Sy, criterion=c) == rel(2.5)


@pytest.mark.parametrize("sm", [50.0, 150.0, 300.0])
def test_points_on_each_failure_line_give_n_equal_one(sm):
    assert fl.goodman(Se * (1 - sm / Sut), sm, Se, Sut) == rel(1.0)
    assert fl.soderberg(Se * (1 - sm / Sy), sm, Se, Sy) == rel(1.0)
    assert fl.gerber(Se * (1 - (sm / Sut) ** 2), sm, Se, Sut) == rel(1.0)
    assert fl.asme_elliptic(Se * math.sqrt(1 - (sm / Sy) ** 2), sm, Se, Sy) == rel(1.0)


def test_safety_factor_scales_inversely_with_load():
    for c in ("goodman", "gerber", "asme-elliptic", "soderberg"):
        n1 = fl.safety_factor(80, 120, Se=Se, Sut=Sut, Sy=Sy, criterion=c)
        n2 = fl.safety_factor(160, 240, Se=Se, Sut=Sut, Sy=Sy, criterion=c)
        assert n1 == rel(2 * n2)


def test_criteria_ordering_for_tensile_mean_stress():
    sa, sm = 90.0, 160.0
    g = fl.goodman(sa, sm, Se, Sut)
    assert fl.gerber(sa, sm, Se, Sut) > g > fl.soderberg(sa, sm, Se, Sy)
    assert fl.asme_elliptic(sa, sm, Se, Sy) > fl.soderberg(sa, sm, Se, Sy)
    assert fl.langer_yield(sa, sm, Sy) == rel(Sy / 250)


def test_compressive_mean_stress_is_not_credited():
    assert fl.goodman(100, -200, Se, Sut) == rel(Se / 100)


# ---------- S-N curve ----------

def test_sn_curve_passes_through_its_two_anchor_points():
    c = SNCurve(Sut=700, Se=300, f=0.85)
    assert c.strength(1e3) == rel(0.85 * 700)
    assert c.strength(1e6) == rel(300)
    assert c.cycles(0.85 * 700) == rel(1e3)
    assert c.cycles(400) == rel(1e3 * (400 / (0.85 * 700)) ** (1 / c.b))
    assert c.cycles(299) == math.inf


@pytest.mark.parametrize("Sut", [500, 700, 1000, 1400])
def test_estimated_fatigue_fraction_is_in_the_textbook_band(Sut):
    f = SNCurve(Sut=Sut, Se=0.5 * Sut).f
    assert 0.76 < f < 0.91          # Shigley's chart: about 0.9 at 490 MPa, falling to about 0.77


def test_equivalent_reversed_stress_lies_on_the_goodman_line():
    sa, sm = 120.0, 200.0
    s_rev = fl.equivalent_reversed_stress(sa, sm, Sut)
    assert fl.goodman(sa, sm, s_rev, Sut) == rel(1.0)


# ---------- shafts ----------

def test_pure_reversed_bending_reduces_to_the_classic_formula():
    Ma, n, Kf = 120e3, 2.0, 1.7
    d = fl.de_goodman_diameter(n=n, Se=Se, Sut=Sut, Ma=Ma, Kf=Kf)
    assert d == rel((32 * n * Kf * Ma / (math.pi * Se)) ** (1 / 3))


def test_diameter_and_safety_factor_round_trip():
    kw = dict(Se=Se, Sut=Sut, Ma=142e3, Tm=124e3, Kf=1.58, Kfs=1.39)
    d = fl.de_goodman_diameter(n=1.5, **kw)
    assert fl.de_goodman_safety(d=d, **kw) == rel(1.5)


def test_shaft_formula_agrees_with_von_mises_stresses_and_goodman():
    kw = dict(Ma=90e3, Ta=20e3, Mm=30e3, Tm=110e3, Kf=1.6, Kfs=1.3)
    d = 30.0
    sa, sm = fl.von_mises_stresses(d=d, **kw)
    sigma = 32 * 1.6 * 90e3 / (math.pi * d**3)
    tau = 16 * 1.3 * 20e3 / (math.pi * d**3)
    assert sa == rel(math.hypot(sigma, math.sqrt(3) * tau))
    assert fl.de_goodman_safety(d=d, Se=Se, Sut=Sut, **kw) == rel(fl.goodman(sa, sm, Se, Sut))


def test_asme_shaft_is_never_larger_than_goodman_for_the_same_loads():
    kw = dict(Ma=142e3, Tm=124e3, Kf=1.58, Kfs=1.39)
    d_g = fl.de_goodman_diameter(n=1.5, Se=Se, Sut=Sut, **kw)
    d_a = fl.de_asme_diameter(n=1.5, Se=Se, Sy=Sy, **kw)
    assert d_a <= d_g


# ---------- rainflow and Miner ----------

def test_reversals_drop_intermediate_points():
    assert fl.reversals([0, 1, 2, 3, 2, 1, 1, 4]) == [0, 3, 1, 4]


def test_rainflow_matches_the_astm_e1049_example():
    # ASTM E1049-85, Fig. 6: expected range -> counts
    cycles = fl.rainflow([-2, 1, -3, 5, -1, 3, -4, 4, -2])
    counts = {}
    for r, _, c in cycles:
        counts[r] = counts.get(r, 0) + c
    assert counts == {3: 0.5, 4: 1.5, 6: 0.5, 8: 1.0, 9: 0.5}


def test_rainflow_agrees_with_an_independent_implementation():
    rf = pytest.importorskip("rainflow")
    rng = np.random.default_rng(7)
    for _ in range(20):
        x = np.cumsum(rng.normal(size=400))
        ours = sorted((round(r, 9), round(m, 9), c) for r, m, c in fl.rainflow(x))
        theirs = sorted((round(r, 9), round(m, 9), c) for r, m, c, *_ in rf.extract_cycles(x))
        assert ours == theirs


def test_rainflow_accounts_for_every_excursion_exactly_once():
    # a half cycle is one excursion, a full cycle two: summed, they must give
    # the total path length of the turning-point sequence
    rng = np.random.default_rng(3)
    for x in (np.sin(np.linspace(0, 2 * np.pi * 50, 5001)), np.cumsum(rng.normal(size=1000))):
        path = np.abs(np.diff(fl.reversals(x))).sum()
        assert sum(2 * c * r for r, m, c in fl.rainflow(x)) == rel(path)


def test_miner_constant_amplitude():
    c = SNCurve(Sut=700, Se=300, f=0.85)
    sa, k = 400.0, 1000
    D = fl.miner_damage([(2 * sa, 0.0, 1.0)] * k, c)
    assert D == rel(k / c.cycles(sa))
    assert fl.miner_damage([(2 * 250.0, 0.0, 1.0)] * k, c) == 0.0      # below Se: no damage
    assert fl.miner_damage([(2 * sa, 150.0, 1.0)] * k, c) > D            # tensile mean hurts


def test_worked_shaft_example_converges_to_the_design_factor():
    import importlib.util, pathlib
    path = pathlib.Path(__file__).parents[1] / "examples" / "shaft_shoulder.py"
    spec = importlib.util.spec_from_file_location("shaft_shoulder", path)
    ex = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(ex)
    d, Kf, Kfs, Se, _ = ex.solve()
    sa, sm = fl.von_mises_stresses(d=d, Ma=ex.Ma, Tm=ex.Tm, Kf=Kf, Kfs=Kfs)
    assert fl.goodman(sa, sm, Se, ex.Sut) == rel(ex.n_design, rel=1e-6)
    assert 1 < Kfs < ex.Kts and 1 < Kf < ex.Kt


def test_gerber_does_not_lose_its_digits_at_small_mean_stress():
    """n must approach Se / sigma_a as the mean stress vanishes (it used to drop to 0)."""
    for sm in (1e-3, 1e-6, 1e-9, 0.0, -10.0):
        assert fl.gerber(100, sm, 200, 600) == pytest.approx(2.0, rel=1e-6)
    # and the point (n sa, n sm) lies on the parabola
    n = fl.gerber(120, 90, 200, 600)
    assert n * 120 / 200 + (n * 90 / 600) ** 2 == pytest.approx(1.0)


def test_static_compression_is_safe_for_fatigue():
    for crit in ("goodman", "gerber", "asme-elliptic", "soderberg"):
        assert fl.safety_factor(0, -50, Se=200, Sut=600, Sy=400, criterion=crit) == math.inf


def test_sn_curve_round_trips_at_both_ends():
    for Sut in range(400, 1500, 37):
        c = fl.SNCurve(Sut, 0.3 * Sut)
        assert c.cycles(c.strength(1e3)) == pytest.approx(1e3)      # rounding used to raise here
        assert c.cycles(c.strength(5e5)) == pytest.approx(5e5)
