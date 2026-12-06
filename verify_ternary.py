"""Exact periodic autocorrelation check for the ternary Legendre certificates."""
import json
from pathlib import Path


def difference_counts(word, lag):
    counts = [0, 0, 0]
    for i, left in enumerate(word):
        right = word[(i + lag) % len(word)]
        counts[(left - right) % 3] += 1
    return counts


def check(item):
    n = item["n"]
    words = [list(map(int, item[name])) for name in ("A", "B")]
    k = (n + 1) // 3
    if (n + 1) % 3 or n < 2:
        raise ValueError(f"invalid length {n}")
    expected = [2 * k - 2, 2 * k, 2 * k]
    for word in words:
        if len(word) != n or [word.count(i) for i in range(3)] != [k-1, k, k]:
            raise ValueError(f"length {n}: bad composition")
        for g in item.get("multipliers", []):
            if any(word[g["u"] * i % n] != g["sign"] * word[i] % 3 for i in range(n)):
                raise ValueError(f"length {n}: invalid indexed multiplier {g}")
    for lag in range(1, n):
        left, right = (difference_counts(w, lag) for w in words)
        joint = [x + y for x, y in zip(left, right)]
        if joint != expected:
            raise ValueError(f"length {n}, lag {lag}: {joint} != {expected}")
    return f"{n}: checked {n-1} nonzero lags, joint counts {expected}"


if __name__ == "__main__":
    data = json.loads(Path(__file__).with_name("ternary-certificates.json").read_text())
    for item in data:
        print(check(item))
