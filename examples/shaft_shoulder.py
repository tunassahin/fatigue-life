"""Worked example: size a rotating shaft at a shoulder fillet for infinite life.

A shaft carries a steady torque and a bending moment that is fully reversed because
the shaft rotates. The fillet radius is 10 % of the small diameter. The size factor
and notch sensitivity both depend on the diameter, so we iterate.

Run:  python examples/shaft_shoulder.py
"""

import pathlib
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))  # run from a fresh clone

import fatigue_life as fl  # noqa: E402

# Material: medium-carbon cold-drawn steel
Sut, Sy = 690.0, 580.0           # MPa

# Loads at the shoulder
Ma = 140e3                       # N*mm, alternating bending (rotation)
Tm = 120e3                       # N*mm, steady torque
n_design = 1.5

# Stress concentration at the shoulder (r/d = 0.1, D/d = 1.2), read from
# Peterson-type charts: these are inputs, not computed here.
Kt, Kts = 1.7, 1.5


def solve(d_guess=30.0, tol=1e-6):
    d = d_guess
    for it in range(50):
        r = 0.1 * d
        Kf = fl.fatigue_stress_concentration(Kt, fl.notch_sensitivity(Sut, r, "bending"))
        Kfs = fl.fatigue_stress_concentration(Kts, fl.notch_sensitivity(Sut, r, "torsion"))
        Se = fl.endurance_limit(Sut, finish="machined", d=d, load="bending")["Se"]
        d_new = fl.de_goodman_diameter(n=n_design, Se=Se, Sut=Sut, Ma=Ma, Tm=Tm, Kf=Kf, Kfs=Kfs)
        if abs(d_new - d) < tol:
            return d_new, Kf, Kfs, Se, it + 1
        d = d_new
    raise RuntimeError("did not converge")


if __name__ == "__main__":
    d, Kf, Kfs, Se, iters = solve()
    sa, sm = fl.von_mises_stresses(d=d, Ma=Ma, Tm=Tm, Kf=Kf, Kfs=Kfs)
    print(f"converged in {iters} iterations")
    print(f"Kf = {Kf:.3f}, Kfs = {Kfs:.3f}, Se = {Se:.1f} MPa")
    print(f"minimum diameter (DE-Goodman, n = {n_design}): d = {d:.2f} mm")
    print(f"von Mises stresses at d: sigma_a' = {sa:.1f} MPa, sigma_m' = {sm:.1f} MPa")
    for c in ("goodman", "gerber", "asme-elliptic", "soderberg"):
        n = fl.safety_factor(sa, sm, Se=Se, Sut=Sut, Sy=Sy, criterion=c)
        print(f"  {c:14s} n = {n:.3f}")
    print(f"  first-cycle yield (Langer) n_y = {fl.langer_yield(sa, sm, Sy):.2f}")

    # The same loads checked statically (yield only, no fatigue, no notch):
    d_static = (16 * n_design / (3.141592653589793 * Sy)
                * (4 * Ma**2 + 3 * Tm**2) ** 0.5) ** (1 / 3)
    print(f"static yield check alone would give d = {d_static:.2f} mm"
          f"; fatigue needs a {(d / d_static - 1) * 100:.0f} % larger shaft")
