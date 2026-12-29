#!/usr/bin/env python3
"""First-crossing regression for Lemma 7. Exact rational arithmetic throughout.

1. Enumerate entire killed paths of bounded length and identify both cuts.
2. Enumerate stopped forward prefixes separately, without completing paths.
3. Compare every middle-list mass, disaggregated by both outer lengths.
4. Remove the length restriction by two separate absorbing-chain calculations.
   The suffix calculation uses forward transitions and terminal death, without
   applying detailed balance to reverse its weight. Compare only at the end.
"""

from collections import defaultdict
from fractions import Fraction as F


def solve(matrix, data):
    """Solve (I - matrix)x = data using exact forward elimination."""
    n = len(data)
    a = [[F(i == j) - matrix[i][j] for j in range(n)] + [F(data[i])]
         for i in range(n)]
    for i in range(n):
        k = next(k for k in range(i, n) if a[k][i])
        a[i], a[k] = a[k], a[i]
        for j in range(i + 1, n):
            if a[j][i]:
                ratio = a[j][i] / a[i][i]
                for h in range(i, n + 1):
                    a[j][h] -= ratio * a[i][h]
    x = [F(0)] * n
    for i in range(n - 1, -1, -1):
        x[i] = (a[i][-1] - sum(a[i][j]*x[j] for j in range(i+1, n))) / a[i][i]
    assert all(x[i] == data[i] + sum(t*y for t, y in zip(matrix[i], x))
               for i in range(n))
    return x


def check(m, k, edges, threshold, max_jumps):
    vertices = range(len(m))
    rates = [dict() for i in vertices]
    label = {}
    for i, j, conductance, value in edges:
        assert i != j and (i, j) not in label
        rates[i][j] = F(conductance, m[i])
        rates[j][i] = F(conductance, m[j])
        label[i, j], label[j, i] = value, -value
    exit_rate = [k[i] + sum(rates[i].values()) for i in vertices]
    start = [F(a*b) for a, b in zip(m, k)]
    stop = [k[i]/exit_rate[i] for i in vertices]
    trans = [{j: q/exit_rate[i] for j, q in rates[i].items()} for i in vertices]
    assert all(sum(trans[i].values()) + stop[i] == 1 for i in vertices)

    def cut(path):
        value = 0
        for num, (i, j) in enumerate(zip(path, path[1:]), 1):
            value += label[i, j]
            if abs(value) >= threshold:
                return num
        return None

    actual = defaultdict(F)
    counts = defaultdict(int)

    def whole(path, mass):
        """Forward generation uses no factorization of the middle."""
        a = path[-1]
        length = len(path) - 1
        if stop[a]:
            counts["whole"] += 1
            left, right = cut(path), cut(path[::-1])
            if left is not None and right is not None:
                if left + right <= length:
                    mid = path[left:length-right+1]
                    actual[left, mid, right] += mass * stop[a]
                    counts["ordered"] += 1
                    if left + right == length:
                        counts["coincident"] += 1
                        if not k[mid[0]]:
                            counts["coincident_zero"] += 1
                else:
                    counts["overlap"] += 1
        if length < max_jumps:
            for j, p in trans[a].items():
                whole(path + (j,), mass * p)

    prefix = defaultdict(F)

    def stopped(i, x, length, mass):
        if length < max_jumps:
            for j, p in trans[i].items():
                y = x + label[i, j]
                if abs(y) >= threshold:
                    prefix[length+1, j] += mass * p
                else:
                    stopped(j, y, length+1, mass*p)

    for i in vertices:
        if start[i]:
            whole((i,), start[i])
            stopped(i, 0, 0, start[i])

    # Predict all possible triples, including the zero-jump middle.
    predicted = {}
    def middle(mid, weight, left, initial):
        j = mid[-1]
        free = max_jumps - left - len(mid) + 1
        for right in range(1, free + 1):
            last = prefix.get((right, j), 0)
            if last:
                predicted[left, mid, right] = initial * weight * last / (m[j]*exit_rate[j])
        if free > 1:
            for v, p in trans[j].items():
                middle(mid+(v,), weight*p, left, initial)

    for (length, i), mass in prefix.items():
        if length < max_jumps:
            middle((i,), F(1), length, mass)
    assert predicted == dict(actual)
    assert counts["ordered"] and counts["overlap"] and counts["coincident"]
    assert counts["coincident_zero"] and any(length > 1 for length, i in prefix)
    # Negative controls: dropping the endpoint factor, or requiring a jump
    # inside the middle, changes the resulting measure.
    assert any(value * m[mid[-1]] * exit_rate[mid[-1]] != value
               for (_, mid, _), value in actual.items())
    assert sum(value for (_, mid, _), value in actual.items() if len(mid) == 1) > 0

    # No truncation. Integer displacements keep the pre-crossing state finite.
    states = [(i, x) for i in vertices for x in range(1-threshold, threshold)]
    index = {s: j for j, s in enumerate(states)}
    coefficients = [[F(0) for z in states] for u in states]
    for h, (i, x) in enumerate(states):
        for j, p in trans[i].items():
            y = x + label[i, j]
            if abs(y) < threshold:
                coefficients[index[j, y]][h] += p
    visits = solve(coefficients, [start[i] if x == 0 else F(0) for i, x in states])
    mu = [F(0) for i in vertices]
    for h, (i, x) in enumerate(states):
        for j, p in trans[i].items():
            if abs(x+label[i, j]) >= threshold:
                mu[j] += visits[h]*p
    assert sum(mu) + sum(visits[h]*stop[i]
                          for h, (i, x) in enumerate(states)) == sum(start)

    # At i, enumerate suffixes by *prepending* an edge i->j to a suffix
    # starting at j. In reverse it appends displacement -g_ij to that suffix.
    coefficients = [[F(0) for z in states] for u in states]
    for h, (j, x) in enumerate(states):
        for i in vertices:
            if j in trans[i]:
                z = x - label[i, j]
                if abs(z) < threshold:
                    coefficients[index[i, z]][h] += trans[i][j]
    tails = solve(coefficients, [stop[i] if x == 0 else F(0) for i, x in states])
    beta = [sum(p*tails[index[j, x]] for j, p in trans[i].items()
                for x in range(1-threshold, threshold)
                if abs(x-label[i, j]) >= threshold) for i in vertices]
    assert all(beta[i] == mu[i]/(m[i]*exit_rate[i]) for i in vertices)
    assert any(mu[i] and not k[i] for i in vertices)
    assert any(mu[i] > sum(prefix.get((l, i), 0) for l in range(1, max_jumps+1))
               for i in vertices)

    # Sum all middle lengths directly under the original embedded matrix.
    # Check that this dominates the truncated count and is at most the
    # first-crossing mass. Check the tilted version by the continuous generator.
    for tilt in (F(1), F(2, 3)):
        middle_kernel = [[trans[i].get(j, F(0))*tilt for j in vertices] for i in vertices]
        tail_value = solve(middle_kernel, beta)
        total = sum(a*b for a, b in zip(mu, tail_value))
        finite = sum(v*tilt**(len(mid)-1) for (_, mid, _), v in actual.items())
        assert 0 < finite < total <= sum(mu)
        # Uniformize with a single rate instead of dividing each row separately.
        uniform = max(exit_rate) + 1
        other = [[(1 - exit_rate[i]/uniform) if i == j
                  else tilt * rates[i].get(j, F(0)) / uniform
                  for j in vertices] for i in vertices]
        v = solve(other, [mu[i] / (m[i]*uniform) for i in vertices])
        assert v == tail_value and sum(mu[i]*v[i] for i in vertices) == total

    print(f"{counts['whole']} complete lists, {counts['ordered']} ordered cuts, "
          f"{counts['coincident']} coincident ({counts['coincident_zero']} at zero killing), "
          f"{len(actual)} nonzero length/list cells.")
    return counts["whole"], counts["ordered"], counts["coincident_zero"], len(actual)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for these checks")
    results = [
        check((2, 3, 5), (1, 0, 2),
              [(0, 1, 2, 1), (0, 2, 3, 3), (1, 2, 1, 2)], 2, 9),
        check((2, 3, 5, 7), (1, 0, 0, 1),
              [(0, 1, 1, 1), (1, 2, 2, 1), (2, 3, 3, 1), (3, 0, 5, 1)], 2, 10),
        check((3, 1, 2), (0, 3, 1),
              [(0, 1, 3, -1), (0, 2, 1, 3), (1, 2, 2, 1)], 3, 10)]
    total = tuple(map(sum, zip(*results)))
    assert total == (6142, 4752, 441, 2717)
    print("Totals:", total)
    print("Exact prefix and suffix systems, zero-jump middles and two tilts passed.")
    print("These finite regressions do not prove the general maximal inequality.")
