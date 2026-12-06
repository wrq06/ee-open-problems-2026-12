"""Exact verification of the five-state prescribed-gain example. Python 3 stdlib."""
from fractions import Fraction
from itertools import zip_longest

P = (108, 54, 470, 75, 130, 15)
B = (894, 72, 321, 18, 15)


def multiply(p, q):
    result = [0] * (len(p) + len(q) - 1)
    for i, pi in enumerate(p):
        for j, qj in enumerate(q):
            result[i + j] += pi * qj
    return result


def subtract(p, q):
    return [a - b for a, b in zip_longest(p, q, fillvalue=0)]


def parity(p, start):
    return [(-1)**i * a for i, a in enumerate(p[start::2])]


def routh(coefficients):
    descending = [Fraction(c) for c in reversed(coefficients)]
    if len(descending) == 1:
        assert descending[0]
        return 0
    m = (len(descending) + 1) // 2
    prev, curr = descending[::2], descending[1::2]
    curr += [Fraction(0)] * (m - len(curr))
    first = [prev[0], curr[0]]
    while len(first) < len(descending):
        assert curr[0] != 0, "zero pivot"
        following = [prev[j + 1] - prev[0] * curr[j + 1] / curr[0]
                     for j in range(m - 1)] + [Fraction(0)]
        first.append(following[0])
        prev, curr = curr, following
    assert all(first)
    return sum(a * b < 0 for a, b in zip(first, first[1:]))


def pencil(gain):
    return [a + gain * b for a, b in zip_longest(P, B, fillvalue=0)]


def divide_imaginary_pair(coefficients, squared_frequency):
    remainder = list(coefficients)
    quotient = [0] * (len(remainder) - 2)
    for power in reversed(range(len(quotient))):
        quotient[power] = remainder[power + 2]
        remainder[power] -= quotient[power] * squared_frequency
        remainder[power + 2] = 0
    assert not any(remainder)
    return quotient


if __name__ == '__main__':
    poles_squared = (2, 3, 5, 6)
    exact_crossing = subtract(multiply(parity(P, 1), parity(B, 0)),
                              multiply(parity(P, 0), parity(B, 1)))
    factored = [225]
    for x in poles_squared:
        factored = multiply(factored, [-x, 1])
    assert exact_crossing == factored
    assert routh(P) == routh(B) == 0
    print("P and B are strictly Hurwitz. Crossing polynomial factors at 2, 3, 5, 6.")
    for k, x in enumerate(poles_squared, 1):
        cubic = divide_imaginary_pair(pencil(k), x)
        assert routh(cubic) == 0
        print(f"gain {k}, crossing +/-i sqrt({x}), other three poles strictly stable")
    for k, expected in zip((0, Fraction(3, 2), Fraction(5, 2), Fraction(7, 2), 5),
                           (0, 2, 0, 2, 0)):
        assert routh(pencil(k)) == expected
        print(f"test gain {k}, right-half-plane poles {expected}")
