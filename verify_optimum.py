#!/usr/bin/env python3
"""Independent rational checks of the single-coordinate optimum at p=2.

The scalar tree recursion is tested against positive definiteness of tI-A.
Here A is the matrix of the group-sum quadratic form, with positive entries.
Taking absolute values can only increase the numerator, so this tests the
nonnegative optimization too. All comparisons use exact fractions.
"""

from fractions import Fraction as Q


def above_by_matrix(matrix, trial):
    """LDL elimination. All pivots are positive iff trial > top eigenvalue."""
    n = len(matrix)
    a = [[(trial if i == j else 0) - matrix[i][j]
          for j in range(n)] for i in range(n)]
    for k in range(n):
        if a[k][k] <= 0:
            return False
        for i in range(k + 1, n):
            factor = a[i][k] / a[k][k]
            for j in range(k + 1, i + 1):
                a[i][j] -= factor * a[j][k]
    return True


def above_by_groups(m, b, depth, weight, trial):
    """Bottom-up minimization over child masses, allowing a short last child."""
    values = [trial - 1] * m
    for level in range(1, depth + 1):
        if min(values) <= 0:
            return False
        values = [1 / sum(1 / c for c in values[i:i+b]) - (weight / b)**level
                  for i in range(0, len(values), b)]
    assert len(values) == 1
    return values[0] > 0


def fast_root(m, b, depth, weight, trial):
    """Use one partial bin per level, rejecting any nonpositive proper value.

    Return the sign at the root, with -1 for all rejected trials.
    """
    prefix = [Q(1)]
    widths = [1]
    level_weights = [Q(1)]
    for _ in range(depth):
        widths.append(b * widths[-1])
        level_weights.append(weight * level_weights[-1])
        prefix.append(prefix[-1] + level_weights[-1])

    def value(size, level):
        if size == widths[level]:
            return (trial - prefix[level]) / size
        width = widths[level - 1]
        full, extra = divmod(size, width)
        inverse = Q(0)
        if full:
            c = (trial - prefix[level-1]) / width
            if c <= 0:
                return -1
            inverse += full / c
        if extra:
            c = value(extra, level-1)
            if c <= 0:
                return -1
            inverse += 1 / c
        return 1 / inverse - level_weights[level] / widths[level]

    v = value(m, depth)
    return (v > 0) - (v < 0)


def test(b, depth, weight, m):
    levels = [b**k for k in range(depth + 1)]
    matrix = [[sum(weight**k / L for k, L in enumerate(levels)
                   if i // L == j // L)
               for j in range(m)] for i in range(m)]
    flat = sum(map(sum, matrix)) / m
    bound = sum(weight**k * min(1, Q(m, L)) for k, L in enumerate(levels))
    divides = m % max(L for L in levels if L <= m) == 0
    assert (flat == bound) == divides
    row_sums = list(map(sum, matrix))
    assert (row_sums[0] == row_sums[-1]) == divides
    probes = 0

    def sign(t):
        nonlocal probes
        probes += 1
        fast = fast_root(m, b, depth, weight, t)
        assert above_by_groups(m, b, depth, weight, t) == (fast > 0)
        assert above_by_matrix(matrix, t) == (fast > 0)
        return fast

    assert sign(Q(1, 2)) < 0
    assert sign(bound + Q(1, 10**8)) > 0
    if divides:
        assert sign(flat) == 0 and sign(flat - Q(1, 10**8)) < 0
    else:
        assert sign(flat) < 0 and sign(bound) > 0
        # A specific perturbation beats the flat vector. It preserves positivity.
        gap = row_sums[0] - row_sums[-1]
        t = min(Q(1, 2), gap / (2 * flat))
        x = [Q(1)] * m
        x[0] += t
        x[-1] -= t
        num = sum(x[i]*x[j]*matrix[i][j] for i in range(m) for j in range(m))
        assert num > flat * sum(a*a for a in x)
        lo, hi = flat, bound
        for _ in range(20):
            mid = (lo + hi) / 2
            if sign(mid) > 0:
                hi = mid
            else:
                lo = mid
        assert hi - lo == (bound - flat) / 2**20
    if (b, depth, weight, m) == (2, 2, Q(5, 4), 3):
        assert (flat, bound) == (Q(617, 192), Q(219, 64))
        assert sign(Q("3.27380")) < 0 and sign(Q("3.27381")) > 0
        # Check the larger root (323 + 15 sqrt(41))/128 without radicals.
        assert 0 < (128*Q("3.27380") - 323)**2 < 15**2 * 41
        assert (128*Q("3.27381") - 323)**2 > 15**2 * 41
        print("Confirmed 617/192 < 3.27380 < Lambda_4(3) < 3.27381 < 219/64.")
    return probes


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for these checks")
    cases = probes = 0
    for b, depth, weight in [(2, 0, Q(5, 4)), (2, 2, Q(5, 4)),
                             (2, 3, Q(7, 5)), (2, 4, Q(5, 4)),
                             (3, 2, Q(4, 3)), (4, 2, Q(5, 2))]:
        for m in range(1, b**depth + 1):
            probes += test(b, depth, weight, m)
            cases += 1
    print(f"Matched scalar and matrix comparisons in {cases} cases at {probes} trials.")
    print("All checks passed for these finite choices of parameters at p=2.")
