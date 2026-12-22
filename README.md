# fatigue-life — high-cycle fatigue checks for steel parts

![tests](https://github.com/tunassahin/fatigue-life/actions/workflows/tests.yml/badge.svg)

Most machine parts that break in service don't fail from one big load. They fail from millions of small ones. A static strength check can't see this. This repository works through the classic high-cycle fatigue method (Shigley's approach) as a small, tested Python library: from the endurance limit and stress concentration, through mean-stress criteria and shaft sizing, to rainflow counting and Miner's rule for variable loads.

**Headline example:** a rotating shaft with a shoulder fillet carries 140 N·m of bending and 120 N·m of steady torque. A static yield check with a design factor of 1.5 says **16.6 mm** is enough. The fatigue check with the same factor needs **25.9 mm**, a 56 % larger shaft.

![fatigue criteria and variable-amplitude damage](docs/fatigue.png)

*Left: the four classic mean-stress criteria (Haigh diagram) for the example shaft, with its operating point at Goodman n = 1.5. Right: the same shaft under a variable-amplitude block with rare overloads. Rainflow counting splits the history into cycles, and Miner's rule adds up the damage. Only cycles past the mean-corrected threshold do any damage.*

## What's inside

| Module | What it does |
|---|---|
| `endurance.py` | Endurance limit Se′ and the Marin factors: surface, size, load, temperature and reliability. Neuber notch sensitivity *q* and the fatigue stress-concentration factor K<sub>f</sub> = 1 + q(K<sub>t</sub> − 1) |
| `criteria.py` | Safety factors from the Goodman, Gerber, ASME-elliptic and Soderberg criteria, a first-cycle yield check (Langer), the equivalent completely reversed stress, and a Basquin S-N curve between 10³ and 10⁶ cycles |
| `shaft.py` | Minimum shaft diameter and safety factor (distortion energy + Goodman / ASME elliptic), and the von Mises alternating and mean stresses at a shaft surface |
| `spectrum.py` | Turning-point extraction, three-point rainflow counting (ASTM E1049-85) and Palmgren-Miner damage with a Goodman mean-stress correction |

```python
import fatigue_life as fl

Se = fl.endurance_limit(690, finish="machined", d=26, load="bending")["Se"]   # MPa
n  = fl.safety_factor(130, 87, Se=Se, Sut=690, Sy=580, criterion="goodman")

cycles = fl.rainflow(stress_history)                    # (range, mean, count)
D = fl.miner_damage(cycles, fl.SNCurve(Sut=690, Se=Se))  # failure predicted at D = 1
```

Units are MPa, mm and N·mm throughout. The worked example is in [`examples/shaft_shoulder.py`](examples/shaft_shoulder.py). The diameter changes the size factor and the fillet radius changes the notch sensitivity, so it iterates (6 steps).

## How it is checked

33 tests run in CI on every push. They check the code against references it doesn't control, not against itself:

| Check | Reference |
|---|---|
| Rainflow on the standard example sequence gives exactly 0.5 / 1.5 / 0.5 / 1.0 / 0.5 cycles at ranges 3 / 4 / 6 / 8 / 9 | ASTM E1049-85 worked example |
| Rainflow on 20 random histories of 400 points matches cycle for cycle | the independent [`rainflow`](https://pypi.org/project/rainflow/) package |
| Every excursion in a history is counted exactly once | conservation of total path length |
| Points on each failure line give n = 1, and all four criteria agree when σ<sub>m</sub> = 0 | closed form |
| Gerber > Goodman > Soderberg for tensile mean stress | known ordering |
| The DE-Goodman shaft formula with only reversed bending reduces to d = (32 n K<sub>f</sub> M<sub>a</sub> / π S<sub>e</sub>)<sup>1/3</sup> | closed form |
| The shaft safety factor equals Goodman applied to the von Mises stresses | consistency between modules |
| The S-N line passes through f·S<sub>ut</sub> at 10³ and S<sub>e</sub> at 10⁶ cycles, and the estimated *f* stays in the textbook band of 0.77 to 0.9 | Shigley's construction |
| The Neuber constant in SI matches the original inch–kpsi fit | unit conversion |

```bash
pip install -r requirements.txt
pytest -q                          # 33 tests
python examples/shaft_shoulder.py  # the worked example
python docs/make_figures.py        # regenerate the figures
```

## Limits

These are textbook correlations for **steels in high-cycle fatigue** (10³ to 10⁶ cycles and beyond). They are not a substitute for material test data or a design code.

- K<sub>t</sub> is an input. Read it from Peterson-type charts or compute it with FEM.
- Above about 1400 MPa the endurance limit is capped at 700 MPa. Aluminium and other non-ferrous alloys have no true endurance limit, so the S-N model here does not apply to them.
- Miner's rule ignores load sequence effects. In practice D at failure scatters widely around 1.
- Multiaxial loads are combined with von Mises stresses, which assumes the bending and torsion stresses are in phase.

[THEORY.md](THEORY.md) explains each step in a few lines.

## References

- R. G. Budynas, J. K. Nisbett, *Shigley's Mechanical Engineering Design*, McGraw-Hill (chapters 6 and 7).
- ASTM E1049-85, *Standard Practices for Cycle Counting in Fatigue Analysis*.
- M. A. Miner, *Cumulative damage in fatigue*, J. Appl. Mech. 12 (1945) A159–A164.
- W. D. Pilkey, D. F. Pilkey, *Peterson's Stress Concentration Factors*, Wiley.

## License

MIT
