# The method in plain steps

High-cycle fatigue design answers one question: **will a part survive millions of load cycles, and by what margin?**

## 1. How strong is the material under repeated load? (endurance limit)

A polished, small test bar spun in bending survives forever below a stress called the endurance limit, Se′. For steels, Se′ ≈ 0.5 Sut, capped at 700 MPa.

A real part is not a polished small bar, so Se′ is reduced by the **Marin factors**: Se = ka·kb·kc·kd·ke·Se′.

- **ka (surface):** a rough surface has small cracks to start from. Machined or hot-rolled surfaces are worse than ground ones.
- **kb (size):** a bigger part has more volume and more chance of a flaw.
- **kc (load type):** axial load stresses the whole section, not just the surface. Torsion is compared using von Mises stress.
- **kd (temperature) and ke (reliability):** the 50 % reliability from test data is lowered to 90 %, 99 % and so on.

## 2. How much does the notch hurt? (Kf)

A shoulder, hole or groove raises the local stress by Kt. In fatigue, the material doesn't feel the full Kt, especially at sharp notches in softer steels. Notch sensitivity *q* (Neuber) gives Kf = 1 + q(Kt − 1), which lies between 1 and Kt.

## 3. What about a steady (mean) stress?

Most parts see an alternating stress σa on top of a mean stress σm. A tensile mean stress makes fatigue worse. The criteria draw a failure line in the (σm, σa) plane:

| Criterion | Line | Character |
|---|---|---|
| Goodman | σa/Se + σm/Sut = 1 | straight, slightly conservative, the usual design choice |
| Gerber | σa/Se + (σm/Sut)² = 1 | parabola, fits test data well |
| ASME elliptic | (σa/Se)² + (σm/Sy)² = 1 | ellipse to yield, fits test data well |
| Soderberg | σa/Se + σm/Sy = 1 | straight to yield, most conservative |

The safety factor *n* is how far you can scale the load along the line from the origin before it hits the failure line. A separate first-cycle yield check (Langer) makes sure the part doesn't yield on the very first cycle.

## 4. Shafts

A rotating shaft under a steady bending moment sees fully reversed bending, because each fibre goes from tension to compression every revolution. Steady torque gives mean shear. Combining them with von Mises and Goodman gives a closed-form minimum diameter. The size factor and notch sensitivity both depend on that diameter, so the solution is iterated until it stops changing.

In the example, the static check gives 16.6 mm and fatigue needs 25.9 mm. The difference comes from the reduced endurance limit (241 MPa vs 580 MPa yield) and the notch (Kf ≈ 1.6).

## 5. Finite life and variable loads

Between 10³ and 10⁶ cycles, the S-N curve is a straight line on log-log axes (Basquin). It goes from f·Sut at 10³ cycles to Se at 10⁶.

Real load histories are irregular. **Rainflow counting** breaks a history into closed stress–strain loops (cycles), each with a range and a mean. **Miner's rule** then adds up the damage: D = Σ nᵢ/Nᵢ, and failure is predicted at D = 1. Each cycle is first converted to an equivalent fully reversed stress with Goodman. Cycles that stay below Se after that conversion cause no damage.

In the figure, the design-level cycles do no damage at all. Only the rare overloads use up life. This is why one overload event can matter more than millions of normal cycles.
