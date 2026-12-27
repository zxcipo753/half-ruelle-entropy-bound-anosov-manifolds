#!/usr/bin/env python3
"""Exact finite checks for the Anosov entropy argument. Python 3, standard library.

This is not a theorem prover. The differential geometry, semiclassical
estimates, measure convergence and the limiting argument are analytic.
"""
from fractions import Fraction as F
from itertools import product
from math import factorial

if not __debug__:
    raise SystemExit("Run without -O. These checks use assertions.")


def transpose(a):
    return tuple(zip(*a))


def mul(a, *others):
    for b in others:
        assert len(a[0]) == len(b)
        cols = transpose(b)
        a = tuple(tuple(sum(x*y for x, y in zip(row, col))
                        for col in cols) for row in a)
    return a


def scale(c, a):
    return tuple(tuple(c*x for x in row) for row in a)


def add(a, b, sign=1):
    assert (len(a), len(a[0])) == (len(b), len(b[0]))
    return tuple(tuple(x + sign*y for x, y in zip(r, s)) for r, s in zip(a, b))


def sub(a, b):
    return add(a, b, -1)


def diag(*a):
    return tuple(tuple(F(x if i == j else 0) for j in range(len(a)))
                 for i, x in enumerate(a))


def blocks(a, b, c, d):
    return tuple(x+y for x, y in zip(a+c, b+d))


def det(a):
    (x, y), (z, w) = a
    return x*w-y*z


def inv(a):
    (x, y), (z, w) = a
    return scale(F(1)/det(a), ((w, -y), (-z, x)))


I = diag(1, 1)
Z = diag(0, 0)
J = blocks(Z, I, scale(-1, I), Z)
rot = ((F(3, 5), -F(4, 5)), (F(4, 5), F(3, 5)))


def defocus(rates, exp_length, frame=I):
    """Exact flow for curvature -diag(rates^2) in the specified frame."""
    vals = [F(exp_length)**k for k in rates]
    c = [(x+1/x)/2 for x in vals]
    s = [(x-1/x)/2 for x in vals]

    def turn(v):
        return mul(frame, diag(*v), transpose(frame))

    return blocks(turn(c), turn([x/k for x, k in zip(s, rates)]),
                  turn([x*k for x, k in zip(s, rates)]), turn(c))


def pair(g, x, v):
    y = mul(g, x+v)
    return y[:2], y[2:]


def jacobi():
    # Two transverse directions. The outside tails have curvature -I.
    # The positive segment has length arccos(5/13) and curvature +I.
    focus = scale(F(1, 13), blocks(scale(5, I), scale(12, I),
                                   scale(-12, I), scale(5, I)))
    layers = [defocus((1, 2), 2), defocus((2, 1), 2, rot),
              focus, defocus((1, 1), F(11, 10)), defocus((2, 1), 3),
              defocus((1, 2), 2, transpose(rot)), defocus((1, 1), 8)]
    g = diag(1, 1, 1, 1)
    prefix = []
    for step in layers:
        assert mul(transpose(step), J, step) == J
        g = mul(step, g)
        prefix.append(g)
    # Solve D'(end)+D(end)=0 for the stable initial derivative.
    p, r = pair(g, I, Z)
    q, s = pair(g, Z, I)
    us0 = scale(-1, mul(inv(add(q, s)), add(p, r)))
    assert us0 == transpose(us0)
    uu0 = I
    gap = sub(uu0, us0)
    assert gap[0][0] > 0 and det(gap) > 0
    samples = []
    for g in prefix:
        a, da = pair(g, Z, I)         # independently evolved polar tensor
        b, db = pair(g, I, uu0)
        d, dd = pair(g, I, us0)
        assert min(det(a), det(b), det(d)) > 0
        c = sub(I, mul(d, inv(b)))
        assert a == mul(sub(b, d), inv(gap)) == mul(c, b, inv(gap))
        sphere, uu, us = mul(da, inv(a)), mul(db, inv(b)), mul(dd, inv(d))
        assert all(m == transpose(m) for m in (sphere, uu, us))
        assert sub(sphere, uu) == mul(sub(uu, us), d, inv(b), inv(c))
        samples.append((a, b, c, sphere))
    assert us == scale(-1, I)
    # A scalar or commuting-only implementation would miss this failure.
    a, b, c, sphere = samples[2]
    assert mul(b, c) != mul(c, b)
    assert sphere[0][0] < 0 and det(sphere) > 0
    shrink = det(samples[3][0])/det(a)
    assert shrink == F(55425413689, 57055552290) < 1
    ratios = F(1)
    for i, (a, b, c, _) in enumerate(samples):
        for aa, bb, cc, _ in samples[i+1:]:
            assert mul(a, inv(aa)) == mul(c, b, inv(bb), inv(cc))
            assert det(aa)/det(a) == det(bb)/det(b) * det(cc)/det(c)
        if i:
            ap, bp, _, _ = samples[i-1]
            ratios *= det(a)*det(bp)/(det(ap)*det(b))
    assert ratios == det(samples[-1][2])/det(samples[0][2])
    print("PASS  Jacobi transfer, 7 layers, 21 subintervals, local focusing")
    return samples


def tensor_jumps(samples):
    # Covariant 2-tensors with a neutral radial slot. Compare the recursive
    # evolution with the sum over sources propagated in a single interval.
    def pull(i, j, v):
        m = mul(samples[i][0], inv(samples[j][0]))
        m = ((F(1), F(0), F(0)),) + tuple((F(0),)+row for row in m)
        return mul(transpose(m), v, m)

    jumps = [1, F(2, 3), F(7, 8), 0, F(3, 7), 1, F(1, 2)]
    sources = [tuple(tuple(F((i+1)*(a+2)-b, 2+i+b) for b in range(3))
                     for a in range(3)) for i in range(len(jumps))]
    v = sources[0]
    for j in range(1, len(samples)):
        v = add(scale(jumps[j], pull(j-1, j, v)), sources[j])
        z = scale(0, v)
        coeff = F(1)
        for i in reversed(range(j+1)):
            z = add(z, scale(coeff, pull(i, j, sources[i])))
            coeff *= jumps[i]
        assert z == v
    print("PASS  tensor transport with a neutral slot, sources and a zero jump")


def radial_coefficients():
    """Test the free and jump recurrences in dimension 3 on flat radial monomials away from r=0.

    x=r-rho*t. Use z=i*h as a formal variable. Multiplication by r turns
    radial waves into the 1-D free equation. Compare with the normalized
    coefficient recurrence using W=x/r and a differential observation r H_h.
    Neither a flat ray nor the polynomial observation models an Anosov flow.
    """
    rho = F(2, 3)
    order = 6
    times = [F(0), F(1, 3), F(3, 2), F(5, 2), F(11, 3)]

    def put(out, j, n, c):
        if c and j <= order:
            out[j, n] = out.get((j, n), F(0)) + c
            if out[j, n] == 0:
                del out[j, n]

    # Direct 1-D polynomial evolution on r times the complex amplitude.
    def direct(poly, t, dt):
        obs = {}
        for (j, n), v in poly.items():
            for shift, c in [(0, rho**2), (1, -2*rho*n), (2, n*(n-1))]:
                put(obs, j+shift, n-shift+1, v*c)
                put(obs, j+shift, n-shift, v*c*rho*t)
        out = {}
        for (j, n), v in obs.items():
            assert n >= 0
            for k in range(n//2 + 1):
                c = F(factorial(n), factorial(n-2*k)*factorial(k)) * (dt/2)**k
                put(out, j+k, n-2*k, v*c)
        return out

    # Radial recurrence on f itself. W^{-1} Delta (W x^n)=n(n+1)x^(n-2).
    def normalized(poly, t, dt):
        out = {}
        for (j, n), v in poly.items():
            coeffs = [rho**2, -2*rho*(n+1), n*(n+1)]
            for shift, c in enumerate(coeffs):
                for offset, b in [(0, rho*t), (1, F(1))]:
                    k, m, y = 0, n-shift+offset, v*b*c
                    while y and j+shift+k <= order:
                        put(out, j+shift+k, m, y)
                        k += 1
                        y *= m*(m+1)*dt/(2*k)
                        m -= 2
        return out

    def times_x(poly):
        return {(j, n+1): v for (j, n), v in poly.items()}

    f = {(0, 0): F(1), (0, 3): F(-1, 7), (0, 9): F(5, 2)}
    g = times_x(f)
    for t, t1 in zip(times, times[1:]):
        f = normalized(f, t, t1-t)
        g = direct(g, t, t1-t)
        assert times_x(f) == g
    assert set(j for j, n in g) == set(range(order+1))
    print("PASS  radial transport and differential observations through order 6")


def signed_histories():
    # An invariant vector with truly signed word matrix elements.
    # U = 2u u^t - I. On u-perp it acts by -1.
    u = ((F(3, 5),), (F(4, 5),))
    unitary = sub(scale(2, mul(u, transpose(u))), I)
    assert mul(unitary, u) == u and mul(transpose(unitary), unitary) == I
    scores = (-2, 3)
    mean = F(6, 5)
    variance = F(144, 25)
    count = 0
    for n in range(1, 11):
        m0 = m1 = m2 = 0
        negative = False
        for word in product(range(2), repeat=n):
            value = u[word[0]][0]*u[word[-1]][0]
            for i, j in zip(word, word[1:]):
                value *= unitary[j][i]
            negative |= value < 0
            s = sum(scores[i] for i in word)
            m0 += value
            m1 += s*value
            m2 += s*s*value
            count += 1
        assert m0 == 1 and m1 == n*mean
        # Each pair separated by k contributes mean^2 + (-1)^k variance.
        assert m2 == (n*mean)**2 + (n % 2)*variance
        assert negative == (n > 1)
    print("PASS  %d signed histories, first and second derivatives" % count)


def walsh():
    # H/2 is the real 4-letter Hadamard transform. The state (1,0,0,1)
    # gives two equally likely digits before a site is revisited. A 2-site
    # shift visits each site twice in 4 steps. Work with the integer
    # matrices of 2 V P_i.
    h4 = ((1, 1, 1, 1), (1, -1, 1, -1), (1, 1, -1, -1), (1, -1, -1, 1))
    assert mul(transpose(h4), h4) == scale(4, diag(1, 1, 1, 1))
    vector = (1, 0, 0, 1)
    psi = tuple(x*y for x in vector for y in vector)
    eye = tuple(tuple(int(i == j) for j in range(16)) for i in range(16))
    psi_norm_sq = sum(x*x for x in psi)
    assert psi_norm_sq == 4
    assert tuple(sum(a*b for a, b in zip(r, vector)) for r in h4) == tuple(
        2*b for b in vector)

    def step(a, m):
        # V e_(i,b) = sum_c H_(c,i) e_(b,c) / 2
        return tuple(tuple(h4[c][a]*v for v in m[4*a+b])
                     for b, c in product(range(4), repeat=2))

    def inspect(word, m):
        n = len(word)
        if n >= 2:
            i = 4*word[0]+word[1]
            # Only this column is occupied. Thus its norm gives the operator norm.
            assert all(sum(abs(x) for x in row) == abs(row[i]) == 1 for row in m)
            assert F(sum(row[i]**2 for row in m), 4**n) == F(16, 4**n)
        val = sum(x*y*z for x, row in zip(psi, m) for y, z in zip(row, psi))
        moment = F(val, psi_norm_sq * 2**n)
        # Contract each site independently. Only first and last visits
        # test the support of vector. Interior visits can carry a sign.
        expected = F(1)
        for site in (0, 1):
            visits = word[site::2]
            if visits:
                expected *= F(vector[visits[0]] * vector[visits[-1]], 2)
                for a, b in zip(visits, visits[1:]):
                    expected *= F(h4[b][a], 2)
        assert moment == expected
        if n <= 2:
            assert moment == (F(1, 2**n) if set(word) <= {0, 3} else F(0))
        if word == (0, 0, 1, 0, 0):
            assert moment == F(1, 32)
        if word == (0, 0, 1, 0, 3):
            assert moment == F(-1, 32)
        if n == 5:
            return 1
        return 1 + sum(inspect(word+(a,), step(a, m)) for a in range(4))

    assert inspect((), eye) == sum(4**n for n in range(6))
    print("PASS  1364 nonempty Walsh words, weights and scalar moments")


def mixture():
    # Disjoint invariant components of the one- and two-digit Walsh shifts.
    # Represent logarithms by coefficients in the basis (log 2, log 3).
    def log23(x):
        v = []
        for base in (2, 3):
            e = 0
            while x.numerator % base == 0:
                e += 1
                x /= base
            while x.denominator % base == 0:
                e -= 1
                x *= base
            v.append(e)
        assert x == 1
        return v

    for T in range(1, 6):
        info = [F(0), F(0)]
        jac = [F(0), F(0)]
        mass = F(0)
        for rate, share in [(1, F(1, 3)), (2, F(2, 3))]:
            for word in product((0, 3), repeat=rate*T):
                prob = share / (2**len(word))
                mass += prob
                measure = log23(1/prob)
                expansion = log23(F(4**len(word)))
                for i in range(2):
                    info[i] += prob*measure[i]
                    jac[i] += prob*expansion[i]
        assert mass == 1
        assert jac == [F(10*T, 3), 0]
        assert [x-y/2 for x, y in zip(info, jac)] == [F(-2, 3), 1]
    print("PASS  exact entropy of a 1:2 mixture with two expansion rates")


def moving_pair():
    """One observation in a word. Neither end vector is fixed by U."""
    u = ((F(5, 13),), (F(12, 13),))
    scores = (-3, 2)
    v = u
    amplitudes = [F(1), F(0)]
    pairs = 0
    for n in range(1, 10):
        # The averaged insertion is computed on the freely evolving vector.
        amplitudes[1] += sum(s*v[i][0]**2 for i, s in enumerate(scores))
        v = mul(rot, v)
        assert v != u
        terminal = mul(transpose(rot), v)
        moments = [F(0), F(0)]
        for w in product(range(2), repeat=n):
            z = terminal[w[-1]][0]*u[w[0]][0]
            for i, j in zip(w, w[1:]):
                z *= rot[j][i]
            moments[0] += z
            moments[1] += z*sum(scores[i] for i in w)
            pairs += 1
        assert moments == amplitudes
    assert pairs == 1022
    print("PASS  moving final vector, 1022 ordered products")


def green():
    """Symplectic transfer in graph coordinates, with a neutral channel.

    Each step has a flat direction and an expanding direction. In the flat
    direction the shear grows linearly. Products with rotated frames are
    discrete symplectic models, not geometric realizations.
    """
    def shear(p):
        return blocks(I, p, Z, I)

    def linear(b):
        return blocks(b, Z, Z, transpose(inv(b)))

    def rotate(m, r):
        return mul(r, m, transpose(r))

    # A step is diag(b,b^-*) times a positive shear. Compute its cumulative
    # shear independently by pulling each increment to the initial frame.
    z = diag(1, 1, 1, 1)
    p, b = Z, I
    count = 0
    for r in (I, rot, transpose(rot), I):
        step_b = rotate(diag(2, 1), r)
        step_p = rotate(diag(F(3, 8), 1), r)
        z = mul(linear(step_b), shear(step_p), z)
        p = add(p, mul(inv(b), step_p, transpose(inv(b))))
        b = mul(step_b, b)
        assert p == transpose(p) and p[0][0] > 0 and det(p) > 0
        assert z == mul(linear(b), shear(p))
        if count == 0:
            assert pair(z, Z, I)[0] == diag(F(3, 4), 1)
        # H = E E^* may be singular, and PH need not be symmetric.
        for e in (Z, diag(0, 1), rotate(diag(1, 0), rot),
                  ((F(1), F(2)), (F(-1), F(1)))):
            h = mul(e, transpose(e))
            m = add(I, mul(p, h))
            alt = add(I, mul(transpose(e), p, e))
            assert det(m) == det(alt) >= 1
            assert inv(m) == sub(I, mul(p, e, inv(alt), transpose(e)))
            assert pair(z, I, h)[0] == mul(b, m)
            count += 1
    assert count == 16
    # The flat polar tensor A(t)=t I and U_r=I/r.
    for u, s in product([1, 3, 19], [0, 1, 17, 89]):
        assert mul(scale(u+s, I), inv(scale(u, I))) == add(
            I, mul(scale(s, I), inv(scale(u, I))))
    print("PASS  graph coordinates, 16 restarts and 12 flat comparisons")



def budgets():
    # Sample all sides of the two separate power constraints. The estimates
    # in the proof allow arbitrary constants in front of log(1/h).
    for d, T, K, cost in product([2, 3, 8, 17], [1, 5, 23],
                                  [F(1, 2), 1, 50, 10**4], [-1, 0, F(13, 3)]):
        error_loss = max(0, cost)*F(K)/T
        p = int(error_loss) + 2
        m = p + d//2 + 1
        assert p - error_loss > 1
        assert m+1-F(d, 2) > p
        for L in [97, 1009, 10007]:
            n = F(K)*L // T
            assert n > 0 and n*T <= K*L < (n+1)*T
            assert p*L - cost*n > L
            # Bound the finite floor error in the coefficient of sigma.
            limiting = F((d-1)*T, 2)/K
            actual = F((d-1)*L, 2*n)
            assert 0 <= actual-limiting < limiting/n
    print("PASS  144 truncation and interpolation budgets")


if __name__ == "__main__":
    tensor_jumps(jacobi())
    radial_coefficients()
    signed_histories()
    walsh()
    mixture()
    budgets()
    moving_pair()
    green()
    print("All exact finite checks passed. Analytic estimates are in the manuscript.")
