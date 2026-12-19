"""Variable-amplitude loading: rainflow counting (ASTM E1049-85) and Miner's rule."""

from __future__ import annotations

import math
from typing import Iterable, Sequence

from .criteria import SNCurve, equivalent_reversed_stress


def reversals(series: Iterable[float]) -> list[float]:
    """Keep only the turning points (peaks and valleys) of a load history."""
    out: list[float] = []
    for x in series:
        x = float(x)
        if not out:
            out.append(x)
            continue
        if x == out[-1]:
            continue
        if len(out) >= 2 and (out[-1] - out[-2]) * (x - out[-1]) > 0:
            out[-1] = x            # still going the same way: extend the excursion
        else:
            out.append(x)
    return out


def rainflow(series: Sequence[float]) -> list[tuple[float, float, float]]:
    """Three-point rainflow counting.

    Returns (range, mean, count) tuples, where count is 1.0 for a full cycle and
    0.5 for a half cycle (residue).
    """
    stack: list[float] = []
    cycles: list[tuple[float, float, float]] = []
    for point in reversals(series):
        stack.append(point)
        while len(stack) >= 3:
            X = abs(stack[-1] - stack[-2])
            Y = abs(stack[-2] - stack[-3])
            if X < Y:
                break
            if len(stack) == 3:
                # Y contains the starting point: count it as a half cycle
                cycles.append((Y, 0.5 * (stack[0] + stack[1]), 0.5))
                stack.pop(0)
            else:
                cycles.append((Y, 0.5 * (stack[-2] + stack[-3]), 1.0))
                last = stack.pop()
                stack.pop()
                stack.pop()
                stack.append(last)
    for i in range(len(stack) - 1):
        cycles.append((abs(stack[i + 1] - stack[i]), 0.5 * (stack[i] + stack[i + 1]), 0.5))
    return cycles


def miner_damage(cycles: Iterable[tuple[float, float, float]], curve: SNCurve,
                 mean_correction: bool = True) -> float:
    """Palmgren-Miner damage sum D = sum(n_i / N_i). Failure is predicted at D = 1.

    Ranges are converted to amplitudes; with mean_correction the Goodman line turns
    each (amplitude, mean) pair into an equivalent completely reversed stress.
    Cycles below the endurance limit cause no damage.
    """
    D = 0.0
    for rng, mean, count in cycles:
        sa = 0.5 * rng
        if sa == 0:
            continue
        s_rev = equivalent_reversed_stress(sa, mean, curve.Sut) if mean_correction else sa
        N = curve.cycles(s_rev)
        if math.isfinite(N):
            D += count / N
    return D
