"""Independent certificate check in Z[omega][x] / (x**n - 1).

Each phase is encoded as (constant coefficient, coefficient of omega).
Autocorrelation is evaluated by cyclic integer polynomial multiplication.
"""
import json
from pathlib import Path


def multiply(left, right):
    n = len(left)
    out = [(0, 0)] * n
    for i, (a, b) in enumerate(left):
        for j, (c, d) in enumerate(right):
            k = (i + j) % n
            e, f = out[k]
            out[k] = (e + a*c - b*d, f + a*d + b*c - b*d)
    return out


def autocorrelation(text):
    phases = [(1, 0), (0, 1), (-1, -1)]
    signal = [phases[int(c)] for c in text]
    reversed_signal = [signal[(-j) % len(signal)] for j in range(len(signal))]
    adjoint = [(a-b, -b) for a, b in reversed_signal]
    return multiply(signal, adjoint)


if __name__ == "__main__":
    data = json.loads(Path(__file__).with_name("ternary-certificates.json").read_text())
    for item in data:
        n = item["n"]
        pairs = zip(autocorrelation(item["A"]), autocorrelation(item["B"]))
        got = [(a+c, b+d) for (a,b), (c,d) in pairs]
        expected = [(2*n, 0)] + [(-2, 0)] * (n-1)
        if got != expected:
            raise ValueError(f"length {n}: group-ring identity failed")
        print(f"{n}: group-ring identity verified")
