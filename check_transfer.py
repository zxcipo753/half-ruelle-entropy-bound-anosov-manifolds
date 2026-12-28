"""Exact finite tests of the inequalities in Lemma 5.1 and Theorem 3.

All matrices use rational entries. The tests concern the indicated identities
only. There is no model of the semiclassical limit here.
"""
from fractions import Fraction as Q
from itertools import product


def matrix(n, f):
    return tuple(tuple(Q(f(i, j)) for j in range(n)) for i in range(n))


def eye(n):
    return matrix(n, lambda i, j: i == j)


def add(a, b, k=1):
    return matrix(len(a), lambda i, j: a[i][j] + k * b[i][j])


def transpose(a):
    return tuple(zip(*a))


def mul(a, b, *rest):
    bt = transpose(b)
    z = matrix(len(a), lambda i, j: sum(x * y for x, y in zip(a[i], bt[j])))
    return mul(z, *rest) if rest else z


def inverse(a):
    n = len(a)
    rows = [x + y for x, y in zip(a, eye(n))]
    for k in range(n):
        # Only strictly positive matrices are inverted below.
        pivot = rows[k][k]
        assert pivot > 0
        rows[k] = tuple(x / pivot for x in rows[k])
        for i in range(n):
            if i != k:
                rows[i] = tuple(x - rows[i][k] * y for x, y in zip(rows[i], rows[k]))
    inv = tuple(row[n:] for row in rows)
    assert mul(a, inv) == eye(n)
    return inv


def positive(a):
    """Check positive semidefiniteness, allowing singular Schur complements."""
    assert transpose(a) == a
    while a:
        p = a[0][0]
        assert p >= 0
        if p == 0:
            assert not any(a[0])
            a = tuple(row[1:] for row in a[1:])
        else:
            a = matrix(len(a) - 1, lambda i, j:
                       a[i+1][j+1] - a[i+1][0] * a[0][j+1] / p)


def walk():
    # A rotation followed by opposite shifts, with absorption at the two ends.
    n = 10
    rot = ((Q(3, 5), -Q(4, 5)), (Q(4, 5), Q(3, 5)))
    step = matrix(n, lambda i, j: rot[i % 2][j % 2]
                  if i // 2 == j // 2 + (1 if i % 2 else -1) else 0)
    ident = eye(n)
    left = matrix(n, lambda i, j: i == j and i < 4)
    right = matrix(n, lambda i, j: i == j and i >= 8)
    for scale, level in product((Q(1), Q(4, 5)), (1, 7, 31)):
        v = matrix(n, lambda i, j: scale * step[i][j])
        vt = transpose(v)
        positive(add(ident, mul(vt, v), -1))
        assert mul(v, vt) != mul(vt, v)
        a = left
        c = inverse(add(ident, a, level))
        for j in range(7):
            positive(c)
            positive(add(ident, c, -1))
            positive(add(c, mul(c, left, c), -level))
            if j < 3:
                assert mul(c, right) == right
            if j == 3:
                assert mul(c, right) != right
            a = add(left, mul(v, a, vt))
            nxt = inverse(add(ident, a, level))
            positive(add(c, mul(vt, nxt, v), -1))
            c = nxt
    print('PASS  42 inverse comparisons with noncommuting shifts and two cutoffs')


def centering():
    # R and its conjugate by the swap have identical off-diagonal entries.
    # Their difference saturates the trace-distance inequality for diag(0,a).
    for k, a in product(range(1, 81), (Q(1, 2), Q(7, 3))):
        t = Q(k, 100)
        x, y = (1 - t*t)/(1 + t*t), 2*t/(1 + t*t)
        assert x*x + y*y == 1
        d = abs(x*x - y*y)
        assert d*d == 1 - (2*x*y)**2
        assert abs(a*y*y - a*x*x) == a*d
    print('PASS  160 pure-state identities and sharp trace centering')


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run without optimization.')
    walk()
    centering()
