#!/usr/bin/env python3
"""Exact worst-case INL of an N-resistor Kelvin string under relative tolerance eps.

Model: resistors R_0,...,R_{N-1} each in [1-eps, 1+eps], eps in [0,1).
Tap voltage after the first k resistors from the top:
    V_k = sum_{i=k}^{N-1} R_i / sum_all R_i,   V_N = 0.
Ideal: ideal_k = (N-k)/N.
INL(N,eps) = max |V_k - ideal_k| over all admissible R and all taps k.

Closed form (proved): for every k=1..N-1,
    err_k = 2*k*(N-k)*eps / (N * (N - eps*|N-2*k|)),
and INL(N,eps) = max_k err_k.
(The two aggregated head/tail corners; V depends only on the two sums.)
"""
from __future__ import annotations

from fractions import Fraction
from typing import Iterable


def err_k(N: int, k: int, eps: Fraction) -> Fraction:
    if k <= 0 or k >= N:
        return Fraction(0)
    return Fraction(2 * k * (N - k) * eps, N * (N - eps * abs(N - 2 * k)))


def inl_closed(N: int, eps: Fraction) -> Fraction:
    return max((err_k(N, k, eps) for k in range(1, N)), default=Fraction(0))


def inl_exhaustive(N: int, eps: Fraction) -> Fraction:
    """Corner enumeration over all 2^N endpoint assignments (exact)."""
    worst = Fraction(0)
    one = Fraction(1)
    for mask in range(1 << N):
        R = [((one - eps) if (mask >> i) & 1 else (one + eps)) for i in range(N)]
        S = sum(R)
        for k in range(N + 1):
            Vk = sum(R[k:]) / S if k < N else Fraction(0)
            worst = max(worst, abs(Vk - Fraction(N - k, N)))
    return worst


def half_lsb(N: int) -> Fraction:
    return Fraction(1, 2 * N)
