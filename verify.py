"""Exact finite checks for accelerated recoding. Python 3.10+, standard library.

Run with python -I -S -B verify.py. A failed identity, rank, divisibility,
height bound or expected counterexample raises AssertionError. These tests
do not establish an asymptotic estimate or determine its starting threshold.
Polynomial coefficients are in ascending order. Window widths are explicit
even if the last coefficient of a kernel vector is zero.
"""

from fractions import Fraction
from functools import lru_cache
from itertools import combinations, product, zip_longest
from math import factorial, lcm


def apply(f, x):
    """All complete forward windows, including the last one."""
    return tuple(sum(c * x[i+j] for j, c in enumerate(f))
                 for i in range(len(x)-len(f)+1))


def plus(f, h, scale=1):
    return tuple(a + scale*b for a, b in zip_longest(f, h, fillvalue=0))


def mul(f, h):
    out = [0] * (len(f)+len(h)-1)
    for i, a in enumerate(f):
        for j, b in enumerate(h):
            out[i+j] += a*b
    return tuple(out)


def multiple(f, h):
    """Exact division test over Z[z] for a divisor with nonzero leading term."""
    rem = list(f)
    for i in range(len(f)-len(h), -1, -1):
        c, r = divmod(rem[i+len(h)-1], h[-1])
        if r:
            return False
        for j, b in enumerate(h):
            rem[i+j] -= c*b
    return not any(rem)


def stride(p, q, m):
    return (-p**m,) + (0,)*(m-1) + (q**m,)


def natural(p, q, m):
    return tuple(p**(m-1-j)*q**j for j in range(m))


def orbit(p, q, start, length):
    x, d = [start], []
    for _ in range(length):
        y = (p*x[-1]+q-1)//q
        d.append(q*y-p*x[-1])
        assert 0 <= d[-1] < q and y > x[-1]
        x.append(y)
    return tuple(x), tuple(d)


def check_steps(w, y, p, q, m, D):
    assert len(y) == len(w)+m
    assert all(q**m*y[i+m] == p**m*y[i]+D*b for i, b in enumerate(w))


def check_factor(d, f, b, p, q, m):
    """Here f*b is the stride polynomial. Iterate backwards to the endpoint."""
    assert mul(f, b) == stride(p, q, m)
    w = apply(f, d)
    assert apply(b, w) == apply(stride(p, q, m), d)
    i = next(i for i, z in enumerate(d) if z)
    k = (len(d)-1-i)//m
    assert k >= 1 and i+k*m < len(d) <= i+(k+1)*m
    upper = (Fraction(q, p)**(k*m)*max(d)
             + Fraction(sum(map(abs, b))*max(map(abs, w)), p**m-q**m))
    assert 1 <= abs(d[i]) <= upper
    return w


def natural_cases():
    count = 0
    for p, q in ((3, 2), (5, 3), (7, 6), (9, 8), (63, 8)):
        for start in range(1, 9):
            x, d = orbit(p, q, start, 72)
            for m in range(1, 13):
                f = natural(p, q, m)
                w = check_factor(d, f, (-p, q), p, q, m)
                check_steps(w, x, p, q, m, 1)
                # Negative states and a common multiplier sharing factors with q.
                check_steps(tuple(-z for z in w), tuple(-q*z for z in x),
                            p, q, m, q)
                assert p**(m-1) <= max(w)
                assert (p-q)*max(w) <= (q-1)*(p**m-q**m)
                count += 1
    print("Natural trajectories | stride cases", count)


def composite_control():
    p, q, length = 9, 8, 144
    u = [1]*6
    for i in range(length):
        u.append((p**6*u[i]+q**6-1)//q**6)
    d = tuple(q**6*u[i+6]-p**6*u[i] for i in range(length))
    assert min(d) >= 0 and 1 < max(d) < q**6
    x = apply(natural(p, q, 6), u)
    check_steps(d, x, p, q, 1, 1)
    strides = tuple(range(6, 49, 6))
    for m in strides:
        f = tuple(p**(m-6-j)*q**j if j % 6 == 0 else 0 for j in range(m-5))
        w = check_factor(d, f, stride(p, q, 6), p, q, m)
        check_steps(w, u, p, q, m, 1)
        assert max(w)*(p**6-q**6) <= (q**6-1)*(p**m-q**m)
        assert max(w) < p**m and not multiple(f, natural(p, q, m))
    print("Composite control | non-natural filters", len(strides))


def kernel(rows):
    """Rational elimination followed by clearing each basis denominator."""
    a = [list(map(Fraction, row)) for row in rows]
    n, pivots = len(a[0]), []
    for j in range(n):
        i = len(pivots)
        pivot = next((k for k in range(i, len(a)) if a[k][j]), None)
        if pivot is None:
            continue
        a[i], a[pivot] = a[pivot], a[i]
        a[i] = [v/a[i][j] for v in a[i]]
        for k in range(len(a)):
            if k != i and a[k][j]:
                a[k] = [v-a[k][j]*b for v, b in zip(a[k], a[i])]
        pivots.append(j)
    basis = []
    for free in range(n):
        if free in pivots:
            continue
        v = [Fraction(0)]*n
        v[free] = Fraction(1)
        for i, j in enumerate(pivots):
            v[j] = -a[i][free]
        den = lcm(*(z.denominator for z in v))
        col = tuple(int(den*z) for z in v)
        assert all(sum(x*y for x, y in zip(row, col)) == 0 for row in rows)
        basis.append(col)
    return basis


def part(f, d):
    """Polynomial part of f(z) times sum d_i z^(-i-1)."""
    assert len(d) >= len(f)-1
    return tuple(sum(f[j]*d[j-k-1] for j in range(k+1, len(f)))
                 for k in range(len(f)-1))


def residues(w, p, q, m):
    """For D=1 each initial state has one residue modulo q^(m*phase length)."""
    out = []
    for j in range(m):
        phase = w[j::m]
        mod = q**(m*len(phase))
        inv = pow(p**m, -1, mod)
        value = 0
        for z in reversed(phase):
            value = (q**m*value-z)*inv % mod
        out.append((value, mod))
    return out


def initial(data, D):
    return tuple((D*v+mod//2) % mod-mod//2 for v, mod in data)


def lift(w, p, q, m, D):
    y = list(initial(residues(w, p, q, m), D))
    for i, z in enumerate(w):
        value, rem = divmod(p**m*y[i]+D*z, q**m)
        assert rem == 0
        y.append(value)
    check_steps(w, y, p, q, m, D)
    return tuple(y)


def elimination(d, a, r, m, f, D):
    p, q = 3, 2
    n, t, ell = a+r, a-r, len(f)-1
    assert len(d) == t+n-1 and ell <= t
    rows = [d[i:i+n] for i in range(t)]
    basis = kernel(rows)
    assert len(basis) == 2*r
    w = apply(f, d)
    y = lift(w, p, q, m, D)
    z = y[:m][::-1]
    divisor = stride(p, q, m)
    for P in basis:
        assert not any(apply(P, d))
        assert not any(apply(P, w))
        values = apply(P, y)
        assert len(values) == t-ell+m
        for j in range(m):
            steps = len(range(j, t-ell, m))
            assert values[j] % q**(m*steps) == 0
        # Check the full congruence before imposing zero initial values.
        lhs = plus(mul(P, z), values[:m][::-1], -1)
        assert multiple(plus(mul((q**m,), lhs), part(P, w), D), divisor)
        rhs = plus(mul(f, part(P, d)), mul(P, part(f, d)), -1)
        assert not any(plus(part(P, w), rhs, -1))

    # Impose the zero conditions explicitly. No shortness assumption is tested.
    zero = kernel(rows+[y[j:j+n] for j in range(m)])
    count = 0
    for P, Q in combinations(zero, 2):
        det = plus(mul(P, part(Q, d)), mul(Q, part(P, d)), -1)
        if any(det):
            assert not any(det[2*r-1:])
            assert multiple(mul(f, det), divisor)
            count += 1
    return len(basis), count


def factor_bounds():
    """Enclose pi*e/6 using Machin's identity and the exponential series."""
    def atan(inv):
        # Twelve terms end with a negative term. The next term bounds the error.
        lo = sum(Fraction((-1)**k, (2*k+1)*inv**(2*k+1)) for k in range(12))
        return lo, lo+Fraction(1, 25*inv**25)

    a, b = atan(5)
    c, d = atan(239)
    e_lo = sum(Fraction(1, factorial(k)) for k in range(19))
    # After 1/18!, the ratios of consecutive terms are at most 1/19.
    e_hi = e_lo+Fraction(1, 18*factorial(18))
    return (16*a-4*d)*e_lo/6, (16*b-4*c)*e_hi/6


@lru_cache(maxsize=None)
def height_threshold(a, p, q, m):
    """Certify the integer threshold for unfiltered binary digits.

    After exponentiating the log n bound and raising to 2m, the right
    side is [q^(2a)/(2n p^(a+2m))]^(2m) / [(pi e/6)n]^t.
    Both ends of the rational enclosure must give the same integer cutoff.
    """
    assert 1 <= m < a
    n, t = a+m, a-m
    power = Fraction(q**(2*a), 2*n*p**(a+2*m))**(2*m)
    lo, hi = factor_bounds()
    lower, upper = power/(hi*n)**t, power/(lo*n)**t
    left, right = 0, 1
    while right**(2*m) < upper:
        right *= 2
    while right-left > 1:
        mid = (left+right)//2
        if mid**(2*m) < upper:
            left = mid
        else:
            right = mid
    assert left**(2*m) < lower <= upper <= right**(2*m)
    return right


def integral_phase(phase, m, D, y):
    """Independent forward test for a proposed signed start at (p,q)=(3,2)."""
    for z in phase:
        y, rem = divmod(3**m*y+D*z, 2**m)
        if rem:
            return False
    return True


def exact_height(d, m):
    """Search D until D alone precludes improving the best feasible height."""
    data = residues(d, 3, 2, m)
    best, witness = max(1, *map(abs, initial(data, 1))), 1
    D = 2
    while D < best:
        h = max(D, *map(abs, initial(data, D)))
        if h < best:
            best, witness = h, D
        D += 1
    y = lift(d, 3, 2, m, witness)
    assert max(witness, *map(abs, y[:m])) == best
    # At height best-1 each D must fail in at least one phase for all starts.
    for D in range(1, best):
        assert any(not any(integral_phase(d[j::m], m, D, y0)
                           for y0 in range(1-best, best)) for j in range(m))
    assert best >= height_threshold((len(d)+1)//2, 3, 2, m)
    return witness


def hankel_cases():
    regular = columns = pairs = heights = even = 0
    tested = set()
    for a in range(2, 5):
        for d in product((0, 1), repeat=2*a-1):
            if kernel([d[i:i+a] for i in range(a)]):
                continue
            regular += 1
            for m in range(1, a):
                even += exact_height(d, m) % 2 == 0
                heights += 1
            for r in range(1, a):
                for m in range(1, a-r+2):
                    filters = (((1,), 2), (natural(3, 2, m), 3), ((2, -1), 1))
                    for f, D in filters:
                        c, k = elimination(d, a, r, m, f, D)
                        columns += c
                        pairs += k
                        if k and m > 1:
                            tested.add(D)
    assert tested == {1, 2, 3} and even
    print("Regular binary words", regular, "kernel vectors", columns,
          "nonzero cross determinants", pairs)
    print("Exact common heights", heights, "even minimizing witnesses", even)


def positive_bounds():
    # An anti-triangular Hankel matrix with ones on the anti-diagonal.
    # Check every D below the certified threshold, including even D.
    for a in (12, 14, 20):
        d = (0,)*(a-1)+(1,)+tuple(int(i % 3 == 1) for i in range(a-1))
        assert not kernel([d[i:i+a] for i in range(a)])
        for m in (2, 3):
            data = residues(d, 9, 8, m)
            cutoff = height_threshold(a, 9, 8, m)
            assert cutoff > 1
            for D in range(1, cutoff):
                assert max(map(abs, initial(data, D))) >= cutoff
            lift(d, 9, 8, m, cutoff-1)
            print("Positive bound | order", a, "stride", m,
                  "multipliers tested", cutoff-1)


def bounded_search():
    # A finite sample only. Search the entire stated coefficient and height boxes.
    x, d = orbit(3, 2, 1, 32)
    for m in (2, 3):
        f = natural(3, 2, m)
        cap, height = max(f), max(x[:m])
        target = max(apply(f, d))
        winners = set()
        for coeffs in product(range(-cap, cap+1), repeat=m):
            g = list(coeffs)
            while g and not g[-1]:
                g.pop()
            if not g:
                continue
            w = apply(g, d)
            cost = max(map(abs, w))
            if cost > target:
                continue
            data = residues(w, 3, 2, m)
            if any(max(map(abs, initial(data, D))) <= height
                   for D in range(1, height+1)):
                assert cost == target
                winners.add(tuple(g))
        assert winners == {f, tuple(-c for c in f)}
        print("Bounded search | stride", m, "coefficient cap", cap,
              "height cap", height, "minimum", target, "minimizers", len(winners))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O so all assertions are enabled.")
    natural_cases()
    composite_control()
    hankel_cases()
    positive_bounds()
    bounded_search()
    print("All finite checks passed.")
