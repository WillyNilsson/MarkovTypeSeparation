#!/usr/bin/env python3
"""Independent finite tests for the single-coordinate martingale appendix.

Standard Python only. Uses p=2, b=2 and b^(p*sigma)=5/4 as an arithmetic
fixture, not as the branching parameter of the large-b induction.
Builds every ray and every consecutive interval from the definition.
"""
from functools import lru_cache
from itertools import combinations, product
from fractions import Fraction as F
from random import Random

if not __debug__:
    raise RuntimeError("Enable assertions for these checks")

weight = F(5, 4)
signs = (-1, 1)


def path(root, s):
    return {root + s[:i]: a for i, a in enumerate(s)}


def vertices(d):
    return [v for i in range(d) for v in product(signs, repeat=i)]


@lru_cache(None)
def stencils(d, m):
    # Every hierarchy subtree of height m and every one of its full rays.
    return [[tuple(path(v, s).items()) for s in product(signs, repeat=m)]
            for i in range(0, d, m) for v in product(signs, repeat=i)]


def b2_by_level(d, x):
    # No estimate on number of occupied levels is used here.
    out = []
    for h in range(d.bit_length()):
        m = 2 ** h
        total = 0
        for rays in stencils(d, m):
            peak = 0
            for ray in rays:
                if not any(v in x for v, _ in ray):
                    continue
                sums = [0]
                for v, s in ray:
                    sums.append(sums[-1] + s*x.get(v, 0))
                # max absolute consecutive sum, endpoints in either order
                peak = max(peak, max(sums) - min(sums))
            total += peak * peak
        out.append(F(total, m))
    return out


def weighted(levels):
    return sum(weight**i * z for i, z in enumerate(levels))


def sparse_bound(d, m):
    return weighted([min(1, F(m, 2**i)) for i in range(d.bit_length())])


def h2(x):
    return sum(v*v for v in x.values())


def branch_tests():
    count = atoms = 0
    for d in (1, 2, 4, 8):
        for v in vertices(d):
            assert weighted(b2_by_level(d, {v: 1})) == sparse_bound(d, 1)
            atoms += 1
        for i in range(d.bit_length()):
            m = 2**i
            # Include proper subtrees near the last level as well as root.
            for start in sorted({0, d-m}):
                root = (1,) * start
                for s in product(signs, repeat=m):
                    x = path(root, s)
                    values = b2_by_level(d, x)
                    assert values == [m*min(1, F(m, 2**j))
                                      for j in range(d.bit_length())]
                    assert weighted(values) == m * sparse_bound(d, m)
                    count += 1
        expected = {1: F(1), 2: F(18, 13), 4: F(244, 129), 8: F(2952, 1157)}
        assert sparse_bound(d, d)/sparse_bound(d, 1) == expected[d]
        print("height", d, "full branch squared ratio at theta=1, r=p=2",
              sparse_bound(d, d)/sparse_bound(d, 1))
    # Fix the path, but change a nonfinal sign WITHOUT changing the path.
    wrong = path((), (1,)*4)
    wrong[(1,)] = -1
    assert weighted(b2_by_level(4, wrong)) < 4*sparse_bound(4, 4)
    print(count, "aligned branches and", atoms,
          "unit vectors passed. Misaligned negative control is strictly smaller.")


def exhaustive_sparse():
    count = 0
    for m in (1, 2, 3, 4):
        target = sparse_bound(4, m)
        attained = False
        for subset in combinations(vertices(4), m):
            for s in product(signs, repeat=m):
                x = dict(zip(subset, s))
                values = b2_by_level(4, x)
                assert all(z <= m*min(1, F(m, 2**j)) for j, z in enumerate(values))
                assert weighted(values) <= m*target
                attained |= weighted(values) == m*target
                count += 1
        assert attained == (m in (1, 2, 4))
    print(count, "signed sparse arrays of height 4 passed.")


def projection_and_quotient():
    rng = Random(20261229)
    n = 0
    for d in (2, 4, 8):
        for i in range(d.bit_length()):
            m = 2**i
            for _ in range(5):
                root = tuple(rng.choice(signs) for _ in range(d-m))
                u = path(root, tuple(rng.choice(signs) for _ in range(m)))
                x = {v: rng.randrange(-8, 9) for v in vertices(d)}
                t = F(sum(s*x[v] for v, s in u.items()), m)
                assert m*t*t <= h2(x)
                xl, ul = b2_by_level(d, x), b2_by_level(d, u)
                assert all(t*t*q <= z for q, z in zip(ul, xl))
                # On u the minimizing scalar z for H(u-z)^2+a*B(z)^2
                # is 1/(1+a*A) times u. Compare to a generic vector z=x.
                for a in (F(1, 11), F(1), F(13, 5)):
                    c = a*sparse_bound(d, m)
                    split = 1/(1+c)
                    best = m*c/(1+c)
                    assert m*(1-split)**2 + a*split**2*weighted(ul) == best
                    projected = m*(1-t)**2 + a*t*t*weighted(ul)
                    cost = sum((u.get(v, 0)-x[v])**2 for v in x) + a*weighted(xl)
                    assert best <= projected <= cost
                    n += 1
    print(n, "projection and quotient comparisons passed.")


def additional_lengths():
    # Test the packing bound and the divisibility criterion for b=2 and 3.
    checks = 0
    for b, d, levels in ((2, 8, (1, 2, 4, 8)), (3, 9, (1, 3, 9))):
        sharp = []
        for m in range(1, d+1):
            u = path((), tuple((-1)**i for i in range(m)))
            actual = []
            for L in levels:
                raw = 0
                for rays in stencils(d, L):
                    peak = 0
                    for ray in rays:
                        # Here explicitly evaluate every nonempty interval.
                        sums = [0]
                        for v, s in ray:
                            sums.append(sums[-1] + s*u.get(v, 0))
                        peak = max(peak, max(abs(t-a) for a, t in combinations(sums, 2)))
                    raw += peak**2
                assert F(raw, L) == (m//L)*L + F((m%L)**2, L)
                actual.append(F(raw, L))
            expected = [m*min(1, F(m, L)) for L in levels]
            assert all(x <= y for x, y in zip(actual, expected))
            assert (actual == expected) == (m % max(L for L in levels if L <= m) == 0)
            if actual == expected:
                sharp.append(m)
            checks += 1
        print("b =", b, "height", d, "sharp at", sharp)
    print(checks, "packing and divisibility comparisons passed.")


if __name__ == "__main__":
    branch_tests()
    exhaustive_sparse()
    projection_and_quotient()
    additional_lengths()
    print("All checks passed. These tests do not establish the walk bound.")
