# SPDX-License-Identifier: Apache-2.0
"""Certify a finite-rank homodyne tail witness. Python 3.11, python-flint 0.9.0."""
from functools import cache
from pathlib import Path
from flint import arb, ctx

ctx.prec = 100
M = 10_000_000
A = arb(908722) / M
delta = arb(1) / 100000
B = A - delta
beta = arb(38) / 25
t = arb(13) / 5
lam = arb(797) / 1000


def require(condition):
    if not condition:
        raise ArithmeticError("uncertified inequality")


def records():
    rows = {"P": [], "F": []}
    for line in Path(__file__).with_name("weights.txt").read_text().splitlines():
        label, r, w = line.split()
        require(int(w) > 0)
        rows[label].append((arb(int(r)) / M, int(w)))
    return rows["P"], rows["F"]


P, F = records()
require(sum(w for _, w in P) == 397500)
require(2 * arb.pi() * 397500 / M < arb(1) / 4 and 2 * arb.pi() * lam > 5)
require(all(r >= arb(1) / 2 and r <= 1 for r, _ in P))
require(all(r > 0 and r < 64 for r, _ in F))
require(sum(w / (64 - r) for r, w in F) < B * M)
zero = arb(0)
one = arb(1)


def bound(rows, lo, hi, y=zero, gaussian=False):
    """Common convex majorant from log v <= log R + v/R - 1."""
    mid = (lo + hi) / 2
    radius = (hi - lo) / 2
    y2 = y * y
    base = slope = curve = zero
    for b, w in rows:
        # v(u) = (u - b + y^2)^2 + 4 b y^2
        d = mid - b + y2
        v = d * d + 4 * b * y2
        R = (v + radius * radius).mid()
        require(R > 0)
        c = w / R
        base += w * (R / (b*b)).log() + c * (v - R)
        slope += c * d
        curve += c
    if gaussian:
        base += 2*M*(A*y2 - B*mid)
        slope -= M*B
    return ((base + radius * (2 * abs(slope) + radius * curve)) / (2*M)).upper()


@cache
def envelope(j, n):
    # x in [j/n,(j+1)/n].
    return bound(F, (arb(j)/n)**2, (arb(j+1)/n)**2, gaussian=True)


@cache
def trigonometric(i, j, n):
    # beta*s lies in the interval arg, including all interior extrema.
    arg = beta * arb(arb(i+j)/(2*n), arb(j-i)/(2*n))
    u = arg.sin() ** 2
    left, right = max(zero, u.lower()), min(one, u.upper())
    require(left <= right)
    return min(zero, bound(P, left, right))


def one_dimensional():
    # Keep delta*x^2 of Gaussian decay for integration.
    S = (beta*t).sinh() ** 2
    L = sum(w * (one + S/b).log() for b, w in P) / M
    require(bound(F, arb(64), arb(64), gaussian=True) < -1)
    count = 0
    stack = [(j, 1) for j in range(8)]
    while stack:
        j, n = stack.pop()
        count += 1
        require(n < 2**25)
        shifted = bound(F, (arb(j)/n)**2, (arb(j+1)/n)**2, t/2, True)
        if envelope(j, n) < one/10 and 2 * shifted + L - t < -lam:
            continue
        stack.extend([(2*j, 2*n), (2*j+1, 2*n)])
    return count


def two_dimensional():
    count = 0
    stack = [(i, j, 1) for i in range(8) for j in range(i+1)]
    while stack:
        i, j, n = stack.pop()
        if j > i or i+j+2 < n:
            continue
        require(n < 2**25)
        count += 1
        z = envelope(i, n) + envelope(j, n)
        if z < -lam:
            continue
        z += trigonometric(max(n, i+j), i+j+2, n)
        if z < -lam:
            continue
        z += trigonometric(max(0, i-j-1), i-j+1, n)
        if z < -lam:
            continue
        stack.extend((2*i+a, 2*j+b, 2*n) for a in range(2) for b in range(2))
    return count


if __name__ == "__main__":
    print("Terms in P and F", len(P), len(F), flush=True)
    print("Line intervals visited", one_dimensional(), flush=True)
    print("Plane squares visited", two_dimensional(), flush=True)
    print("Certified amplitude rate 797/1000, rank coefficient 159*pi/2000 < 1/4")
