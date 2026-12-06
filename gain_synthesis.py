"""Synthesize an integer SISO plant for any rational positive gain endpoints.

Example: python gain_synthesis.py 1 2 3 4
Input: an even-length list of strictly increasing positive integers or fractions.
Output: denominator P and numerator B in ascending powers of s, and certificates.
Uses only the Python standard library.
"""
import argparse
from fractions import Fraction
from math import gcd, lcm
from functools import reduce
from itertools import zip_longest

from gain_certificate import divide_imaginary_pair, multiply, parity, routh, subtract


def polyval(poly, value):
    answer = 0
    for coefficient in reversed(poly):
        answer = value * answer + coefficient
    return answer


def product_with_roots(roots):
    poly = [1]
    for root in roots:
        poly = multiply(poly, [-root, 1])
    return poly


def interpolate_system(matrix, rhs):
    rows = [[Fraction(v) for v in row + [out]] for row, out in zip(matrix, rhs)]
    size = len(rows)
    for c in range(size):
        pivot = next((i for i in range(c, size) if rows[i][c]), None)
        if pivot is None:
            raise ArithmeticError("singular interpolation system")
        rows[pivot], rows[c] = rows[c], rows[pivot]
        denom = rows[c][c]
        rows[c] = [v / denom for v in rows[c]]
        for i, row in enumerate(rows):
            if i != c and row[c]:
                rows[i] = [v - row[c] * w for v, w in zip(row, rows[c])]
    return [row[-1] for row in rows]


def odd_parts(gains, degree):
    alpha = list(range(1, 2 * degree, 2))
    beta = list(range(2, 2 * degree, 2))
    a = [(-1)**degree * v for v in product_with_roots(alpha)]
    b = [(-1)**(degree - 1) * v for v in product_with_roots(beta)]
    left = Fraction(alpha[-1])
    right = left + 1
    def graph(x):
        return -polyval(a, x) / polyval(b, x)
    while graph(right) < gains[-1]:
        right = left + 2 * (right - left)
    bounds = [[left, right] for _ in gains]
    # Refine in batches. Nonsingularity and interlacing eventually persist
    # by continuity at the real interpolation data.
    while True:
        for index, gain in enumerate(gains):
            lo, hi = bounds[index]
            for _ in range(4):
                mid = (lo + hi) / 2
                if graph(mid) < gain:
                    lo = mid
                else:
                    hi = mid
            bounds[index] = [lo, hi]
        xs = [(lo + hi) / 2 for lo, hi in bounds]
        if len(set(xs)) < len(xs):
            continue
        rows = [[x**j for j in range(degree)] +
                [k * x**j for j in range(degree)] for k, x in zip(gains, xs)]
        try:
            solution = interpolate_system(rows, [-(-x)**degree for x in xs])
        except ArithmeticError:
            continue
        p = solution[:degree] + [(-1)**degree]
        b_out = solution[degree:]
        brackets = ((p, alpha), (b_out, beta))
        delta = Fraction(1, 4)
        if ((-1)**(degree-1) * b_out[-1] > 0 and
            all(polyval(poly, v-delta) * polyval(poly, v+delta) < 0
                for poly, centers in brackets for v in centers)):
            return xs, p, b_out


def even_parts(xs, po, bo):
    degree = len(po) - 1
    target = product_with_roots(xs)
    # Unknowns: pe[0:d], be[0:d+1]. Equate all 2d+1 coefficients.
    def coeff(p, i):
        return p[i] if 0 <= i < len(p) else 0
    matrix = [[-coeff(bo, i-j) for j in range(degree)] +
              [coeff(po, i-j) for j in range(degree+1)] for i in range(2*degree+1)]
    values = interpolate_system(matrix, target)
    pe = values[:degree] + [0]
    be = values[degree:]
    adjustment = int(max(0, -pe[0] / po[0], -be[0] / bo[0])) + 1
    return ([v + adjustment * w for v, w in zip(pe, po)],
            [v + adjustment * w for v, w in zip_longest(be, bo, fillvalue=0)])


def real_polynomial(even, odd):
    poly = [0] * max(2*len(even)-1, 2*len(odd))
    for offset, branch in enumerate((even, odd)):
        for i, coefficient in enumerate(branch):
            poly[2*i+offset] = (-1)**i * coefficient
    return poly


def synthesize(gains):
    gains = [Fraction(k) for k in gains]
    if (len(gains) % 2 or any(k <= 0 for k in gains) or
        any(k >= h for k, h in zip(gains, gains[1:]))):
        raise ValueError("use an even number of strictly increasing positive gains")
    if not gains:
        return [1, 1], [1], []
    xs, po, bo = odd_parts(gains, len(gains) // 2)
    pe, be = even_parts(xs, po, bo)
    p, b = real_polynomial(pe, po), real_polynomial(be, bo)
    denominator = lcm(*(v.denominator for v in p+b))
    p, b = ([int(denominator*v) for v in poly] for poly in (p, b))
    divisor = reduce(gcd, p+b)
    return [v//divisor for v in p], [v//divisor for v in b], xs


def verify(p, b, xs, gains):
    assert routh(p) == routh(b) == 0
    def at(k):
        return [a+k*z for a,z in zip_longest(p,b,fillvalue=0)]
    crossing = subtract(multiply(parity(p,1), parity(b,0)),
                        multiply(parity(p,0), parity(b,1)))
    assert crossing == [crossing[-1]*v for v in product_with_roots(xs)]
    for k, x in zip(gains, xs):
        assert routh(divide_imaginary_pair(at(k), x)) == 0
    if not gains:
        return
    assert routh(at(0)) == routh(at(gains[-1]+1)) == 0
    for i, (lo, hi) in enumerate(zip(gains, gains[1:]), 1):
        k = (lo+hi)/2
        while True:
            try:
                count = routh(at(k))
                break
            except AssertionError:
                # Each Hurwitz pivot has finitely many exceptional gains as P is stable.
                k = (lo+k)/2
        assert count == 2*(i%2)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("gains", nargs="+", type=Fraction)
    args = parser.parse_args()
    p,b,xs = synthesize(args.gains)
    verify(p,b,xs,args.gains)
    print("P, ascending powers:", p)
    print("B, ascending powers:", b)
    print("Squared crossing frequencies:", ", ".join(map(str, xs)))
    print("Exact Routh and crossing certificates passed in order", len(p)-1)
