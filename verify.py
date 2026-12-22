#!/usr/bin/env python3
"""Finite checks for 'A sublinear Steinitz bound for the real cube'.

Python >= 3.8, standard library only.  Coordinates are integers, rationals or
exact elements of Q(sqrt(2)). No continuous sampling or asymptotic claim is
certified by this program. Run without -O.
"""

from bisect import bisect_right
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import total_ordering
from itertools import combinations, permutations, product
from math import isqrt
from random import Random

if not __debug__:
    raise RuntimeError("Assertions must be enabled")
rng = Random(20261222)
stats = Counter()


@total_ordering
class Quad:
    """Real a+b sqrt(2). Comparison uses only the signs and squares of a,b."""

    __slots__ = ("a", "b")

    def __init__(self, a, b=0):
        self.a, self.b = Q(a), Q(b)

    def __repr__(self):
        return f"({self.a}+{self.b}*sqrt(2))"

    def __hash__(self):
        return hash((self.a, self.b)) if self.b else hash(self.a)

    def __bool__(self):
        return bool(self.a or self.b)

    def __eq__(self, o):
        if isinstance(o, Quad):
            return (self.a, self.b) == (o.a, o.b)
        return self.b == 0 and self.a == o

    def __neg__(self):
        return Quad(-self.a, -self.b)

    def __add__(self, o):
        if isinstance(o, Quad):
            return Quad(self.a + o.a, self.b + o.b)
        return Quad(self.a + o, self.b)

    __radd__ = __add__

    def __sub__(self, o):
        return self + (-o)

    def __rsub__(self, o):
        return (-self) + o

    def __mul__(self, o):
        if isinstance(o, Quad):
            return Quad(self.a * o.a + 2 * self.b * o.b, self.a * o.b + self.b * o.a)
        return Quad(self.a * o, self.b * o)

    __rmul__ = __mul__

    def inv(self):
        n = self.a * self.a - 2 * self.b * self.b
        assert n
        return Quad(self.a / n, -self.b / n)

    def __truediv__(self, o):
        return self * (o.inv() if isinstance(o, Quad) else Q(1) / o)

    def __rtruediv__(self, o):
        return self.inv() * o

    def __pow__(self, n):
        assert isinstance(n, int) and n >= 0
        z = 1
        for _ in range(n):
            z = z * self
        return z

    def __lt__(self, o):
        z = self - o
        a, b = z.a, z.b
        if not b:
            return a < 0
        if b < 0:
            return a <= 0 or a * a < 2 * b * b
        return a < 0 and a * a > 2 * b * b

    def __abs__(self):
        return -self if self < 0 else self

    def __floor__(self):
        # sqrt(2) is between 1 and 2. Binary search in an enclosing interval.
        lo = (self.a - 2 * abs(self.b)).__floor__()
        hi = (self.a + 2 * abs(self.b)).__floor__() + 1
        while hi - lo > 1:
            m = (hi + lo) // 2
            if self < m:
                hi = m
            else:
                lo = m
        return lo


rt = Quad(0, 1)


def fl(x):
    return x.__floor__() if not isinstance(x, int) else x


def div(x, y):
    return (Q(1) * x) / y


def add(x, y):
    assert len(x) == len(y)
    return tuple(a + b for a, b in zip(x, y))


def mul(c, x):
    return tuple(c * a for a in x)


def sub(x, y):
    return add(x, mul(-1, y))


def dot(x, y):
    assert len(x) == len(y)
    return sum(a * b for a, b in zip(x, y))


def norm(x):
    return max(map(abs, x))


def one(x):
    return sum(map(abs, x))


def total(vs, d):
    z = (0,) * d
    for v in vs:
        z = add(z, v)
    return z


def prefixes(vs):
    w = [(0,) * len(vs[0])]
    for v in vs:
        w.append(add(w[-1], v))
    return w


def peak(vs, eps=None):
    if eps is not None:
        assert len(vs) == len(eps)
        vs = [mul(a, v) for a, v in zip(eps, vs)]
    return max(map(norm, prefixes(vs)))


def min_order(vs):
    """Exact minimax DP, retaining an ordering of the indices."""
    n, d = len(vs), len(vs[0])
    assert 1 <= n <= 17
    sums, dp = [(0,) * d], [(0, ())]
    for mask in range(1, 1 << n):
        j = (mask & -mask).bit_length() - 1
        z = add(sums[mask ^ (1 << j)], vs[j])
        sums.append(z)
        val, order, k = min((*dp[mask ^ (1 << i)], i) for i in range(n) if mask & (1 << i))
        dp.append((max(val, norm(z)), order + (k,)))
    val, pi = dp[-1]
    assert sorted(pi) == list(range(n)) and peak([vs[i] for i in pi]) == val
    return val, pi


def sign_dp(vs):
    """Fixed-order optimum via reachable signed sums."""
    cur = {(0,) * len(vs[0]): 0}
    for v in vs:
        nxt = {}
        for z, m in cur.items():
            for sign in (-1, 1):
                p = add(z, mul(sign, v))
                value = max(m, norm(p))
                nxt[p] = min(nxt.get(p, value), value)
        cur = nxt
    return min(cur.values())


def direction(x, p):
    a = tuple(t ** (p - 1) for t in x)
    n = one(a)
    return mul(div(1, n), a) if n else a


def check_coupling():
    # The six representative rows in the coupling table, extended by symmetries.
    rows = [
        ("+00+00", "0000++", "0++000"),
        ("+00+00", "0000++", "0--000"),
        ("+00+00", "000+0+", "0-+-+0"),
        ("+00+00", "--0000", "-0-0++"),
        ("+00+00", "--0+0+", "-0+-+0"),
        ("+-0+-0", "--00++", "-+-0+0"),
    ]
    expected = {"A": (2, 0), "B": (0, 2), "C": (2, 2)}
    couplings = {}
    for key, case in zip(("AAA", "AAB", "AAC", "ABC", "ACC", "CCC"), rows):
        for name, string in zip(key, case):
            assert len(string) == 6
            assert (string.count("+"), string.count("-")) == expected[name]
        for perm in permutations(case):
            for sign in (-1, 1):
                a = [[sign * {"+": 1, "-": -1, "0": 0}[v] for v in row] for row in perm]
                assert all(abs(sum(t)) == 1 for t in zip(*a))
                marg = tuple((u.count(1), u.count(-1)) for u in a)
                couplings[marg] = a
    classes = ((2, 0), (0, 2), (2, 2))
    assert set(couplings) == set(product(classes, repeat=3))
    # Product of barycentric coefficients, with different interior marginals.
    probs = [(Q(1, 4), Q(1, 7)), (Q(2, 7), Q(1, 5)), (Q(1, 9), Q(2, 7))]
    bary = [(1 - 3 * b, 1 - 3 * a, 3 * (a + b) - 1) for a, b in probs]
    assert all(sum(row) == 1 and min(row) > 0 for row in bary)
    atoms = Counter()
    for choice in product(range(3), repeat=3):
        weight = Q(1, 6)
        for j, i in enumerate(choice):
            weight *= bary[j][i]
        for t in zip(*couplings[tuple(classes[i] for i in choice)]):
            atoms[t] += weight
    assert sum(atoms.values()) == 1 and min(atoms.values()) >= 0
    for j in range(3):
        assert tuple(sum(w for t, w in atoms.items() if t[j] == v) for v in (1, -1)) == probs[j]
    # Detailed balance including hold, on a finite test law.
    mass = [1, 3, 8, 12, 16, 12, 8, 3, 1]
    for h in (0, 1, 3, 4, 9):
        out = [0] * len(mass)
        for j, w in enumerate(mass):
            out[j] += w
            for i in (j - h, j + h):
                if 0 <= i < len(mass):
                    transfer = Q(min(w, mass[i]), 3)
                    out[i] += transfer
                    out[j] -= transfer
        assert out == mass

    # Rational exponential coordinates check the cosh second difference.
    def coshlog(u):
        return (u + 1 / u) / 2

    for u in (Q(1, 19), Q(5, 4), Q(2), Q(12345)):
        for h in (Q(1), Q(11, 10), Q(7, 8), Q(3, 2)):
            step = coshlog(u * h) + coshlog(u / h) - 2 * coshlog(u)
            assert step == 2 * coshlog(u) * (coshlog(h) - 1) >= 0
    print(
        "PASS  Six coupling rows, all 27 triples, convex mixture, stationarity and cosh identity"
    )


def sweep(intervals, vectors):
    """Values of a sum of half-open interval functions just after each change."""
    diffs = defaultdict(list)
    for (a, b), v in zip(intervals, vectors):
        assert a < b
        diffs[a].append(v)
        diffs[b].append(mul(-1, v))
    z = (0,) * len(vectors[0])
    for t in sorted(diffs):
        for w in diffs[t]:
            z = add(z, w)
        yield z
    assert not norm(z)


def interval_signs(intervals, us, g, D):
    """Construct the median recursion in Appendix A.1 and verify its actual output."""
    d, s = len(g), D.bit_length() - 1
    n = len(intervals)
    assert n == len(us) and 0 < n <= D**4 and one(g) <= 1
    a, b = zip(*intervals)
    orient = [1 if dot(g, v) >= 0 else -1 for v in us]
    cols = [mul(e, v) for e, v in zip(orient, us)]
    c = [dot(g, v) for v in cols]
    eps = [None] * n

    def recurse(ids):
        if not ids:
            return
        stats["median nodes"] += 1
        # Twice a median to avoid floating point even on integral endpoints.
        cut = sorted(a[j] + b[j] for j in ids)[len(ids) // 2]
        left = [j for j in ids if 2 * b[j] <= cut]
        right = [j for j in ids if 2 * a[j] > cut]
        cross = [j for j in ids if 2 * a[j] <= cut < 2 * b[j]]
        assert len(cross) and 2 * max(len(left), len(right)) <= len(ids)
        assert len(left) + len(right) + len(cross) == len(ids)
        recurse(left)
        recurse(right)
        orders = [sorted(cross, key=lambda j: a[j]), sorted(cross, key=lambda j: -b[j])]
        classes = defaultdict(list)
        for j in cross:
            if c[j] * D**8 <= 1:
                stats["tiny"] += 1
                continue
            r = 0
            while (2 << r) * c[j] <= 1:
                r += 1
            assert r < 8 * s and (1 << r) * c[j] <= 1 < (2 << r) * c[j]
            classes[r].append(j)
        forced, suborders = set(), {}
        for r, js in classes.items():
            q = len(js)
            limit = isqrt(16 * q - 1) + 1
            group = set(js)
            suborders[r] = [[j for j in order if j in group] for order in orders]
            for suborder in suborders[r]:
                forced.update(suborder[:limit])
        assert len(forced) ** 2 <= 800 * s * len(cross)
        stats["forced"] += len(forced)
        stats["free"] += len(cross) - len(forced)
        stats["nontrivial free"] += sum(len(js) for js in classes.values()) - len(forced)
        for _ in range(500):
            for j in cross:
                eps[j] = -1 if j in forced else 2 * rng.getrandbits(1) - 1
            ok = True
            for r, pair in suborders.items():
                for ids2 in pair:
                    val = 0
                    for j in ids2:
                        if j not in forced:
                            val += eps[j] * c[j]
                        if (val * (1 << r)) ** 2 > 4 * len(ids2):
                            ok = False
            if not ok:
                continue
            for order in orders:
                z = (0,) * d
                for j in order:
                    if j not in forced:
                        z = add(z, mul(eps[j], cols[j]))
                    if norm(z) ** 2 > 42 * s * len(cross):
                        ok = False
            if ok:
                break
        else:
            raise AssertionError("did not find a passing family")
        for pair in suborders.values():
            for ids2 in pair:
                val = 0
                for j in ids2:
                    val += eps[j] * c[j]
                    assert val <= 0

    recurse(list(range(n)))
    ans = [e * r for e, r in zip(orient, eps)]
    assert all(e in (-1, 1) for e in ans)
    for z in sweep(intervals, [mul(e, v) for e, v in zip(ans, us)]):
        assert norm(z) ** 2 <= 150**2 * n * s
        assert dot(g, z) * D**8 <= n
    stats["interval calls"] += 1
    return ans


def bin_of(m):
    assert m > 0
    return m.bit_length() - 1


def slots(i, j, m, D):
    """The i-th type is zero-indexed, as are its j-th period and subperiods."""
    b, L = bin_of(m), D * D
    den = (1 << b) * 8 * L * D
    z0 = 2 * i + 1
    out = []
    for part in range(L):
        left = (j * L + part) * den
        base = left // (m * L)
        z = base + 1 + (z0 - base - 1) % (2 * D)
        assert z % (2 * D) == z0 and left < z * m * L < left + den
        t = Q(z, den)
        assert t.denominator == den
        out.append(t)
    return out


def ramp(t, j, m):
    return min(1, max(0, m * t - j))


def test_window(window, vs, ms, g, D):
    """Use all rounds of halving and check both limits at all breakpoints."""
    L, s, m = D * D, bin_of(D), len(window)
    assert 1 <= m <= 2 * D
    times = [slots(i, j, ms[i], D) for i, j in window]
    assert len({x for row in times for x in row}) == L * m
    k = L
    while k > 1:
        pairs, cols = [], []
        for (i, _), ts in zip(window, times):
            assert len(ts) == k
            # Pairing opposite halves, so the intervals need not be disjoint.
            pairs += list(zip(ts[: k // 2], ts[k // 2 :]))
            cols.extend([vs[i]] * (k // 2))
        signs = interval_signs(pairs, cols, g, D)
        new = [[] for _ in times]
        for idx, ((a, b), e) in enumerate(zip(pairs, signs)):
            new[idx // (k // 2)].append(a if e == 1 else b)
        times = list(map(sorted, new))
        k //= 2
    chosen = [slots_row[0] for slots_row in times]
    breaks = {Q(j + off, ms[i]) for i, j in window for off in (0, 1)} | set(chosen)
    err = 0
    for t in sorted(breaks):
        for before in (False, True):
            y = (0,) * len(g)
            for (i, j), tau in zip(window, chosen):
                use = int(tau < t if before else tau <= t)
                y = add(y, mul(use - ramp(t, j, ms[i]), vs[i]))
            assert dot(g, y) * D**2 <= 2 * m
            err = max(err, norm(y))
    assert err**2 <= 400**2 * m * s
    stats["windows"] += 1
    return chosen, err


def schedule(vs, ms):
    """Separated timetable (Appendix A). Returns times and type IDs, an error bound, and the actual peak."""
    d = len(vs[0])
    D = 1 << d.bit_length()
    s, L = bin_of(D), D**2
    H = bin_of(32 * L * D)
    p = 2 * s
    assert 1 << H == 32 * L * D and (D >> 1) < d + 1 <= D
    assert 0 < len(vs) == len(ms) <= d + 1 and min(ms) > 0
    assert all(len(u) == d and norm(u) <= 1 for u in vs)
    by_bin = defaultdict(list)
    for i, m in enumerate(ms):
        by_bin[bin_of(m)].append(i)
    jumps = [[] for _ in ms]
    done = []
    binsizes = {}
    result = []

    def x_at(t, types, before=False):
        x = (0,) * d
        for i in types:
            pos = bisect_right(jumps[i], t)
            if before and pos and jumps[i][pos - 1] == t:
                pos -= 1
            dif = pos - ms[i] * t
            assert -1 <= dif <= 1
            x = add(x, mul(dif, vs[i]))
        return x

    for b, ids in sorted(by_bin.items()):
        h = Q(1, 1 << b)
        windows = defaultdict(list)
        for i in ids:
            for j in range(ms[i]):
                windows[(j << b) // ms[i]].append((i, j))
        earlier = [i for i in done if bin_of(ms[i]) <= b - H]
        latest = [i for i in done if bin_of(ms[i]) > b - H]
        near_bound = sum(u for a, u in binsizes.items() if b - H < a < b)
        max_window_error = 0
        for q, window in sorted(windows.items()):
            t0, t1 = q * h, min(1, (q + 2) * h)
            assert max(Counter(i for i, j in window).values()) <= 2
            assert all(t0 <= Q(j, ms[i]) < t0 + h and Q(j + 1, ms[i]) <= t1 for i, j in window)
            x0 = x_at(t0, done)
            g = direction(x0, p)
            chosen, err = test_window(window, vs, ms, g, D)
            max_window_error = max(max_window_error, err)
            if earlier:
                assert sum(2 * h * ms[i] for i in earlier) <= 1
                assert (
                    sum(bisect_right(jumps[i], t1) - bisect_right(jumps[i], t0) for i in earlier)
                    <= 1
                )
                stats["separated"] += 1
            tests = {t0, t1}
            for i in done:
                tests.update(jumps[i][bisect_right(jumps[i], t0) : bisect_right(jumps[i], t1)])
            for t in tests:
                for before in [False] if t == t0 else [False, True]:
                    diff = sub(x_at(t, done, before), x0)
                    assert norm(diff) <= 2 + 2 * near_bound
                    if earlier:
                        assert norm(sub(x_at(t, earlier, before), x_at(t0, earlier))) <= 2
                    if latest:
                        assert (
                            norm(sub(x_at(t, latest, before), x_at(t0, latest))) <= 2 * near_bound
                        )
            for (i, j), tau in zip(window, chosen):
                assert len(jumps[i]) == j and j < ms[i] * tau < j + 1
                jumps[i].append(tau)
                result.append((tau, i))
        # A bound on both an individual window and the bin. At most two overlap.
        binsizes[b] = 2 * max_window_error
        done += ids
    result.sort()
    assert len(result) == len({t for t, _ in result}) == sum(ms)
    assert all(len(slots_row) == m for slots_row, m in zip(jumps, ms))
    W = total([mul(m, v) for v, m in zip(vs, ms)], d)
    z = (0,) * d
    worst = 0
    for t, i in result:
        for before in (True, False):
            if not before:
                z = add(z, vs[i])
            x = sub(z, mul(t, W))
            assert x == x_at(t, done, before)
            worst = max(worst, norm(x))
            for b, ids in by_bin.items():
                assert norm(x_at(t, ids, before)) <= binsizes[b]
    assert z == W and worst <= len(ms)
    assert sum(
        a * u for b, a in binsizes.items() for c, u in binsizes.items() if b - H < c < b
    ) <= H * sum(u * u for u in binsizes.values())
    stats["schedules"] += 1
    return result, sum(binsizes.values()), worst


def check_intervals():
    # Exhaust all triples of intervals on four endpoints for a signed projection.
    ints = list(combinations(range(4), 2))
    us = [(1, -1), (-1, 0), (1, 1)]
    g = (Q(2, 3), Q(1, 3))
    for intervals in product(ints, repeat=3):
        e = interval_signs(intervals, us, g, 4)
        assert all(dot(g, z) <= 0 for z in sweep(intervals, [mul(a, v) for a, v in zip(e, us)]))
    # Heavy crossing classes with unforced nonzero weights and very small ones.
    d, D = 7, 8
    for _ in range(4):
        n = 320
        intervals = [(rng.randrange(-80, 1), rng.randrange(1, 100)) for _ in range(n)]
        vs = [
            (Q((-1) ** i, 2 ** (i % 3)) if i % 17 else Q(1, 2**35),)
            + tuple(rng.choice([-1, 1]) for _ in range(d - 1))
            for i in range(n)
        ]
        interval_signs(intervals, vs, (1,) + (0,) * (d - 1), D)
    assert stats["nontrivial free"] > 350
    print("PASS  216 interval triples and four 320-interval tests with free nonzero weights")


def check_schedules():
    family = [
        ([(1,), (-1,)], [1, 257]),
        ([(1, 1), (-1, 1), (0, -1)], [3, 5, 8]),
        ([(1, 1, 1), (1, -1, -1), (-1, -1, 1), (-1, 1, -1)], [1, 3, 17, 129]),
        ([(1, Q(-1, 13)), (-1, Q(-1, 13)), (0, 1)], [13, 13, 2]),
        ([(1, -rt / 16), (-1, -rt / 16), (0, rt / 2)], [4, 4, 1]),
        ([(rt / 2, Q(1, 5)), (-rt / 2, Q(3, 7)), (Q(1, 2), -1)], [3, 7, 15]),
    ]
    for vs, ms in family:
        events, bound, actual = schedule(vs, ms)
        assert actual <= bound
        assert Counter(i for _, i in events) == Counter(dict(enumerate(ms)))
    assert stats["separated"] > 0
    # Symbolic index checks at enormous multiplicities. No full traversal here.
    D = 8
    for i, m in enumerate((1, 2**17 + 1, 2**42 - 1, 2**125 + 67, 2**293 + 1)):
        for j in {0, m // 3, m // 2, m - 1}:
            ts = slots(i, j, m, D)
            assert len(set(ts)) == D**2 and j < m * ts[0] < m * ts[-1] < j + 1
    # Using unshifted common endpoints could put many slow jumps at 1/2.
    assert all(Q(2**j, 2 ** (j + 1)) == Q(1, 2) for j in range(12))
    print(
        "PASS  Six complete frequency schedules, separated windows, and selected slots to 2^293+1"
    )


def check_smooth():
    # Exact p=4 smoothness by radical comparisons.
    def sqrt_le_pair(a, b, c):
        # Here: sqrt(a)+b <= sqrt(c), with b >= 0.
        assert min(a, b, c) >= 0
        z = c - a - b * b
        return z >= 0 and z * z >= 4 * a * b * b

    checks = 0
    for x in product((-1, 0, 1), repeat=3):
        for h in product(range(-2, 3), repeat=3):
            a = sum(t**4 for t in x)
            b = sum(t**4 for t in h)
            c = sum(t**4 for t in add(x, h))
            if not a:
                assert c == b
                continue
            # sqrt(ac) <= a+2<x^3,h>+3sqrt(ab). Square, preserving signs.
            f = a + 2 * sum(t**3 * u for t, u in zip(x, h))
            if f >= 0:
                z = a * c - f * f - 9 * a * b
                assert z <= 0 or z * z <= 36 * f * f * a * b
            else:
                assert sqrt_le_pair(a * c, -f, 9 * a * b)
            checks += 1
    print("PASS ", checks, "exact fourth-power smoothness inequalities, plus the origin")


def kernel(vs, affine=False):
    """Return a nonzero linear or affine dependence, or None for an independent family."""
    n = len(vs)
    mat = [list(row) for row in zip(*vs)]
    if affine:
        mat.append([1] * n)
    pivots = []
    for j in range(n):
        r = len(pivots)
        i = next((t for t in range(r, len(mat)) if mat[t][j]), None)
        if i is None:
            continue
        mat[i], mat[r] = mat[r], mat[i]
        a = mat[r][j]
        mat[r] = [div(v, a) for v in mat[r]]
        for t in range(len(mat)):
            if t != r and mat[t][j]:
                mat[t] = list(sub(mat[t], mul(mat[t][j], mat[r])))
        pivots.append(j)
    if len(pivots) == n:
        return None
    j = next(t for t in range(n) if t not in pivots)
    z = [0] * n
    z[j] = 1
    for r, i in enumerate(pivots):
        z[i] = -mat[r][j]
    if affine:
        assert sum(z) == 0 and min(z) < 0 < max(z)
    assert all(dot(z, row) == 0 for row in zip(*vs))
    return z


def floating_signs(vs):
    """Freeze boundary coefficients and check the prefix invariant over Q(sqrt(2))."""
    d = len(vs[0])
    x, free = [], []
    for k in range(len(vs)):
        x.append(0)
        free.append(k)
        while free:
            z = kernel([vs[i] for i in free])
            if z is None:
                break
            step = min(div((1 if dz > 0 else -1) - x[i], dz) for i, dz in zip(free, z) if dz)
            assert step > 0
            for i, dz in zip(free, z):
                x[i] += step * dz
                assert abs(x[i]) <= 1
            active = [i for i in free if abs(x[i]) < 1]
            assert len(active) < len(free)
            free = active
            stats["freezes"] += 1
        assert len(free) <= d
        assert all(dot(x, row) == 0 for row in zip(*vs[: k + 1]))
    signs = [1 if t >= 0 else -1 for t in x]
    assert peak(vs, signs) <= 2 * d * max(map(norm, vs))
    return signs


def class_order(vs):
    """Always perform a sign split, then iterate while above the exact bound."""
    d = len(vs[0])
    assert total(vs, d) == (0,) * d
    target = 2 * d * max(map(norm, vs))
    order = list(range(len(vs)))
    while True:
        seq = [vs[i] for i in order]
        signs = floating_signs(seq)
        before, signed = peak(seq), peak(seq, signs)
        plus = [i for i, e in zip(order, signs) if e == 1]
        minus = [i for i, e in zip(order, signs) if e == -1]
        order = plus + minus[::-1]
        assert sorted(order) == list(range(len(vs)))
        after = peak([vs[i] for i in order])
        assert 2 * after <= before + signed and signed <= target
        stats["splits"] += 1
        if after <= target:
            return order
        # Strict descent among the finitely many permutation radii.
        assert after < before
        stats["repeats"] += 1


def check_floating():
    gen = Random(271828)
    for trial in range(25):
        d = 1 + trial % 4
        n = gen.randint(5, 25)
        raw = [tuple(Q(gen.randint(-100, 100), 100 * d * d) for _ in range(d)) for _ in range(n)]
        mean = mul(Q(1, n), total(raw, d))
        cent = [sub(v, mean) for v in raw]
        if trial % 5 == 0:
            cent.append((0,) * d)
        class_order(cent)
    for z in (Q(1, 2**503), rt / 7, 1):
        seq = [(z,)] * 24 + [(-z,)] * 24
        assert peak(seq) > 2 * z
        order = class_order(seq)
        assert peak([seq[i] for i in order]) <= 2 * z
    assert stats["freezes"] and stats["splits"] >= 28
    print("PASS  Floating variables and sign splitting on 28 centered families")


def dependencies(means, counts):
    K, d = len(means), len(means[0])
    rem, out = list(counts), []
    while any(rem):
        z = list(rem)  # maintain fixed total; normalization is immaterial
        while True:
            ids = [i for i in range(K) if z[i]]
            u = kernel([means[i] for i in ids], affine=True)
            if u is None:
                break
            step = min(div(z[i], w) for i, w in zip(ids, u) if w > 0)
            for i, w in zip(ids, u):
                z[i] -= step * w
            assert min(z) >= 0 and sum(z) == sum(rem)
            assert sum(bool(a) for a in z) < len(ids)
        assert len(ids) <= d + 1
        c = min(div(rem[i], z[i]) for i in ids)
        part = mul(c, z)
        assert all(dot(part, row) == 0 for row in zip(*means))
        prev = sum(bool(a) for a in rem)
        rem = list(sub(rem, part))
        assert min(rem) >= 0 and sum(bool(a) for a in rem) < prev
        out.append(part)
    assert len(out) <= K and total(out, K) == tuple(counts)
    return out


def last_visits(path):
    cells = [tuple(fl(t) for t in v) for v in path]
    last = {c: k for k, c in enumerate(cells)}
    used = set()
    j, n = 0, len(path) - 1
    result = []
    while j < n:
        c = cells[j]
        assert c not in used
        used.add(c)
        end = last[c]
        if end > j:
            result.append((j, end, True))
        if end == n:
            break
        result.append((end, end + 1, False))
        j = end + 1
    assert len(result) <= 2 * len(last)
    assert [t for j, k, _ in result for t in range(j, k)] == list(range(n))
    return result


def pipeline(vs, method=schedule):
    """Keep the original vector indices through each reduction and expansion."""
    n, d = len(vs), len(vs[0])
    zero = (0,) * d
    assert total(vs, d) == zero and max(map(norm, vs)) <= 1
    classes = defaultdict(list)
    for j, v in enumerate(vs):
        cell = tuple(min(2 * d * d - 1, fl((a + 1) * d * d)) for a in v)
        classes[cell].append(j)
    K = len(classes)
    assert K <= (2 * d * d) ** d
    indices, means, ms = [], [], []
    for ids in classes.values():
        u = mul(Q(1, len(ids)), total([vs[j] for j in ids], d))
        cent = [sub(vs[j], u) for j in ids]
        assert max(map(norm, cent)) * d * d <= 1 and total(cent, d) == zero
        pi = class_order(cent)
        ids = [ids[i] for i in pi]
        cent = [cent[i] for i in pi]
        stats["classes"] += 1
        assert peak(cent) * d <= 2
        pre = prefixes(cent)
        assert all(d * (max(row) - min(row)) <= 4 for row in zip(*pre))
        stats["nonconstant classes"] += any(norm(v) for v in cent)
        means.append(u)
        indices.append(ids)
        ms.append(len(ids))
    parts = dependencies(means, ms)
    stats["parts"] += len(parts)
    pos, units = [0] * K, []
    for part in parts:
        amounts = list(map(fl, part))
        assert all(a <= x < a + 1 for a, x in zip(amounts, part))
        stats["fractional"] += sum(a != x for a, x in zip(amounts, part))
        stats["irrational splits"] += sum(isinstance(x, Quad) and bool(x.b) for x in part)
        ids = [i for i in range(K) if amounts[i]]
        if not ids:
            continue
        local = [means[i] for i in ids]
        counts = [amounts[i] for i in ids]
        W = total([mul(m, v) for m, v in zip(counts, local)], d)
        assert norm(W) <= d + 1
        events, _, worst = method(local, counts)
        actual, times = [], [Q(0)]
        err = zero
        for t, j in events:
            i = ids[j]
            item = indices[i][pos[i]]
            pos[i] += 1
            actual.append(item)
            times.append(t)
            err = add(err, sub(vs[item], means[i]))
            assert norm(err) * d <= 4 * (d + 1)
        path = prefixes([vs[i] for i in actual])
        errors = [sub(x, mul(t, W)) for t, x in zip(times, path)]
        R = max(map(norm, errors))
        assert R <= worst + Q(4 * (d + 1), d) and max(map(norm, path)) <= 12 * d
        pieces = last_visits(path)
        assert len(pieces) <= 2 * (24 * d + 1) ** d
        for r, s, same in pieces:
            packet = actual[r:s]
            delta = sub(path[s], path[r])
            assert delta == total([vs[j] for j in packet], d)
            if same:
                assert norm(delta) < 1
                assert (times[s] - times[r]) * norm(W) <= 1 + 2 * R
                for t in range(r, s + 1):
                    lam = div(times[t] - times[r], times[s] - times[r])
                    assert 0 <= lam <= 1
                    endpoint_error = add(mul(1 - lam, errors[r]), mul(lam, errors[s]))
                    inside = sub(path[t], path[r])
                    assert inside == add(mul(lam, delta), sub(errors[t], endpoint_error))
                    assert norm(endpoint_error) <= R and norm(inside) <= 1 + 2 * R
                stats["nonsingle packets"] += len(packet) > 1
                stats["nonzero packets"] += len(packet) > 1 and bool(norm(delta))
                stats["max packet"] = max(stats["max packet"], len(packet))
            else:
                assert s == r + 1 and norm(delta) <= 1
            units.append(packet)
    left = [t for i in range(K) for t in indices[i][pos[i] :]]
    assert len(left) <= K * (d + 1)
    stats["leftovers"] += len(left)
    units += [[i] for i in left]
    assert len(units) <= (2 * d * d) ** d * (2 * (24 * d + 1) ** d + d + 1)
    assert sorted(i for unit in units for i in unit) == list(range(n))
    compressed = [total([vs[j] for j in ids], d) for ids in units]
    assert max(map(norm, compressed)) <= 1 and total(compressed, d) == zero
    optimum, pi = min_order(compressed)
    maxlocal = max(peak([vs[j] for j in u]) for u in units)
    full = [j for k in pi for j in units[k]]
    assert sorted(full) == list(range(n))
    assert peak([vs[j] for j in full]) <= optimum + maxlocal
    if len(units) <= 9:
        assert optimum <= sign_dp([compressed[j] for j in pi])
    stats["pipelines"] += 1
    stats["total input"] += n
    stats["total units"] += len(units)
    return n, len(units)


def check_pipeline(method=schedule):
    # Both methods see identical instances, irrespective of witness search.
    gen = Random(12345)

    def run(items):
        return pipeline(items, method)

    before = stats.copy()
    assert rt * rt == 2 and 1 < rt < 2 and fl(-rt) == -2
    assert rt**41 / rt**40 == rt
    for q in (2**43, 2**131, 2**357):
        assert fl(1 + rt / q) == 1 and fl(1 - rt / q) == 0
        assert fl(-1 + rt / q) == -1 and fl(-1 - rt / q) == -2
    # Unequal irrational LP fractions. Floors leave real singleton remainders.
    a, b = Q(19, 20), rt / 5
    split = [(a, 0), (0, a), (-b, -b), (b - a, b - a)]
    for t in (1, 2, 3):
        run(split * t)
    # The two half-columns have different individual perturbations.
    # Their class means and their compensator are genuinely irrational.
    vs = [(s * Q(5, 8) + (-1) ** j * rt / 1024, -rt / 32) for s in (-1, 1) for j in range(8)] + [
        (0, rt / 2)
    ]
    run(vs)
    # Minimal, very high denominator zero sum with no exact opposite pair.
    for power in (31, 101, 503):
        e = Q(1, 2**power)
        vs = [(1 - e, -e), (-1 + e, -e)] * 5 + [(0, 10 * e)]
        assert run(vs) == (11, 1)
    # Long allocated segments with integral numbers of matched pairs.
    vs = [(1, -Q(1, 128)), (-1, -Q(1, 128))] * 64 + [(0, Q(3, 8)), (0, Q(5, 8))]
    run(vs)
    # A nonintegral number of matched pairs in each of two sparse dependences.
    vs = [(1, -Q(1, 30)), (-1, -Q(1, 30))] * 15 + [(0, Q(1, 2)), (0, Q(3, 10)), (0, Q(1, 5))]
    run(vs)
    for d in (2, 3):
        for _ in range(8):
            base = [tuple(Q(gen.randrange(-9, 10), 9) for _ in range(d)) for _ in range(4)]
            vs = base + [mul(-1, v) for v in base]
            gen.shuffle(vs)
            run(vs)
    run([(0, 0)] * 8)
    run([(1, 1), (-1, -1)] * 4)
    # Boundary points, an irrational mean, a fractional mean, and a zero
    # class exercise the d=1 version of the 12d counting box.
    run([(1,), (-1,)])
    run([(rt / 2,), (-rt / 4,), (-rt / 4,)])
    run([(Q(1, 3),)] * 6 + [(-1,)] * 2)
    run([(0,)])
    for k in (
        "irrational splits",
        "nonconstant classes",
        "leftovers",
        "fractional",
        "nonsingle packets",
        "nonzero packets",
    ):
        assert stats[k] > before[k], k
    assert stats["max packet"] >= 30
    print(
        "PASS  {} via {} on {} original IDs, {} units".format(
            stats["pipelines"] - before["pipelines"],
            method.__name__,
            stats["total input"] - before["total input"],
            stats["total units"] - before["total units"],
        )
    )


def check_cuts():
    # Exhaust small nonzero endpoint walks and all possible last exits.
    count = 0
    for m in range(1, 6):
        for steps in product((-3, -1, 0, 2, 3), repeat=m):
            path = prefixes([(Q(x, 3),) for x in steps])
            W = path[-1][0]
            R = max(abs(x[0] - Q(t, m) * W) for t, x in enumerate(path))
            for r, s, same in last_visits(path):
                if same:
                    assert abs(path[s][0] - path[r][0]) < 1
                    assert Q(s - r, m) * abs(W) <= 1 + 2 * R
                    assert max(abs(path[t][0] - path[r][0]) for t in range(r, s + 1)) <= 1 + 2 * R
            count += 1
    print("PASS ", count, "complete last-visit partitions with straight-line drift")


def check_packet_failures():
    for N, a in product((17, 257, 2**60, 2**201), (1, rt / 2)):
        u, v, c = (1, -div(a, 2 * N)), (-1, -div(a, 2 * N)), (0, a)
        assert add(mul(N, add(u, v)), c) == (0, 0)
        eps = Q(1, 16)
        zmin = -fl(-N * (1 - div(eps, a)))
        # Equality of first-coordinate counts is necessary. Test the boundary.
        assert 0 < zmin <= N
        assert norm(add(mul(zmin - 1, add(u, v)), c)) > eps
        assert norm(add(mul(zmin, add(u, v)), c)) <= eps
        if N <= 257:
            assert peak([u, v] * N + [c]) == 1
            assert [k for k in range(N + 1) if add(mul(k, add(u, v)), c) == (0, 0)] == [N]
        for m in (1, 9, 2**85):
            q = 8
            r = 8 if a == 1 else 6
            marked = [(1, -Q(1, q)), (-1, -Q(1, q))] * (r // 2)
            reset = marked + [(0, Q(r, q))]
            assert peak(reset) == 1 and total(reset, 2) == (0, 0)
            first = m * (N - r // 2)
            assert first > 0 and 2 * first + m * r == 2 * N * m
            assert max(
                norm(sub(v, w))
                for v, w in [
                    (u, (1, 0)),
                    (u, marked[0]),
                    (v, (-1, 0)),
                    (v, marked[1]),
                    (c, reset[-1]),
                ]
            ) <= Q(1, q)
            drift = norm(mul(first, add(u, v)))
            assert drift == m * a * (1 - Q(r, 2 * N)) and 2 * drift > m
            if N <= 257 and m <= 9:
                grid = [(1, 0), (-1, 0)] * first + reset * m
                real = [u, v] * first + ([u, v] * (r // 2) + [c]) * m
                assert len(real) == len(grid)
                assert peak(grid) == 1 and peak(real) >= drift
                assert total(real, 2) == total(grid, 2) == (0, 0)
    for q, h in product((2, 3, 7), (2, 3, 6, 31)):
        counts = [q**j for j in range(h + 1)]
        rows = [tuple(q * (i == j) - (i + 1 == j) for j in range(h + 1)) for i in range(h)]
        assert all(dot(row, counts) == 0 for row in rows)
        assert all(counts[i + 1] == q * counts[i] for i in range(h)) and counts[0] == 1
        assert sum(counts) > q and Q(sum(counts), 3 * q) > 1
        if h == 2 and q == 2:
            assert [
                x
                for x in product(*(range(u + 1) for u in counts))
                if all(dot(row, x) == 0 for row in rows)
            ] == [(0, 0, 0), tuple(counts)]
        if h <= 3:
            cols = [tuple(Q(x, q) for x in col) for col in zip(*rows)]
            full = [v for v, m in zip(cols, counts) for _ in range(m)]
            assert norm(total(full[:q], h)) > 0
            delta = Q(1, 3 * q)
            packets = [[v + (s * delta,) for v in full] for s in (1, -1)]
            assert norm(total(packets[0], h + 1)) == len(full) * delta
            assert total((v for block in packets for v in block), h + 1) == (0,) * (h + 1)
    delta = Q(1, 32)
    word = [1, -1 + delta]
    for depth in range(1, 66):
        assert sum(word) == delta
        assert peak([(x,) for x in word + [-delta]]) == depth
        assert peak([(1,), (delta,), (-1,)]) == 1 + delta
        good = [1, -1] * (depth - 1) + [1, -1 + delta, -delta]
        assert sorted(good) == sorted(word + [-delta]) and peak([(x,) for x in good]) == 1
        word = [1] + word + [-1]
    # Distinct near-unit types, all with individual count error at most 1.
    for k in (2, 8, 65):
        plus = [(1 - Q(i, 5 * k),) for i in range(k)]
        assert peak(plus + [mul(-1, v) for v in plus]) >= Q(4 * k, 5)
    # The normalized positive dependence is a vertex, yet the first
    # coordinate of this quota-respecting schedule reaches k.
    for k in (1, 2, 4, 11):
        rows = [(1,) * k + (-1,) * k]
        for start in (0, k):
            for j in range(start + 1, start + k):
                rows.append(tuple(int(i == start) - int(i == j) for i in range(2 * k)))
        vs = list(zip(*rows))
        assert total(vs, 2 * k - 1) == (0,) * (2 * k - 1)
        assert kernel(vs, affine=True) is None
        assert peak(vs) == k
        times = [Q(2 * i + 1, 4 * k) for i in range(2 * k)]
        assert times[k - 1] < Q(1, 2) < times[k]
        for t in times:
            assert all(abs(int(tau <= t) - t) <= 1 for tau in times)
    print(
        "PASS  Tiny-packet, balanced-grid, long-packet drift, nested expansion and count examples"
    )


def hadamard(d):
    rows = [(1,)]
    while len(rows) < d:
        rows = [v + v for v in rows] + [v + mul(-1, v) for v in rows]
    assert len(rows) == d and all(dot(v, w) == d * (v == w) for v in rows for w in rows)
    return rows


def check_splits():
    checks = 0
    for base in [
        [(1, 0), (-1, 1), (0, -1)],
        [(rt / 2, 1), (-rt / 2, -1), (1, 0), (-1, 0)],
        [(1, -Q(1, 6)), (-1, -Q(1, 6))] * 3 + [(0, 1)],
        [(1, -rt / 8), (-1, -rt / 8)] * 2 + [(0, rt / 2)],
    ]:
        U, pi = min_order(base)
        good = [base[i] for i in pi]
        E = sign_dp(good)
        assert U <= E == min(peak(good, e) for e in product((-1, 1), repeat=len(base)))
        for _ in range(4):
            rng.shuffle(base)
            for e in product((-1, 1), repeat=len(base)):
                u = [v for v, s in zip(base, e) if s == 1]
                v = [v for v, s in zip(base, e) if s == -1]
                assert 2 * peak(u + v[::-1]) <= peak(base) + peak(base, e)
                checks += 1
    for d in (2, 4, 8, 16):
        H = hadamard(d)
        pairs = [v for u in H for v in (u, mul(-1, u))]
        assert peak(pairs) == 1
        if d <= 8:
            for signs in product((-1, 1), repeat=d):
                t = total([mul(e, v) for e, v in zip(signs, H)], d)
                assert dot(t, t) == d * d and norm(t) ** 2 >= d
        if d <= 4:
            stream = H + [mul(-1, v) for v in H]
            assert sign_dp(stream) ** 2 >= d and min_order(stream)[0] == 1
        simplex = [v[1:] for v in H]
        assert total(simplex, d - 1) == (0,) * (d - 1)
        for subset in combinations(simplex, d // 2):
            z = total(subset, d - 1)
            assert dot(z, z) * 4 == d * d and (d - 1) * norm(z) ** 2 * 4 >= d * d
    for d in range(1, 65):
        m = 1 << bin_of(d + 1)
        rows = hadamard(m)[1:]
        padded = rows + [rows[0]] * (d - m + 1)
        assert len(padded) == d and {x for row in padded for x in row} == {-1, 1}
        assert all(sum(row) == 0 for row in padded)
        subset = range(m // 2)
        z = tuple(sum(row[j] for j in subset) for row in padded)
        assert norm(z) == norm(z[: m - 1]) and 4 * norm(z) ** 2 * (m - 1) >= m * m
    print("PASS ", checks, "transference splits, signed optima, Hadamard gaps and half-subsets")


def size_sensitive(ints, cols, g, D):
    """Search with a dyadic bias and validate both full prefix orders exactly."""
    n, d, s = len(cols), len(g), bin_of(D)
    seeds = [1 if dot(g, v) >= 0 else -1 for v in cols]
    u = [mul(a, v) for a, v in zip(seeds, cols)]
    groups = defaultdict(list)
    for j, v in enumerate(u):
        val = dot(g, v)
        if val * D**8 >= 1:
            b = 0
            while val * (2 << b) <= 1:
                b += 1
            groups[b].append(j)
    order1 = sorted(range(n), key=lambda i: ints[i][0])
    order2 = sorted(range(n), key=lambda i: -ints[i][1])
    bias = [Q(0)] * n
    for ids in groups.values():
        keep = set(ids)
        for order in (order1, order2):
            for j, i in enumerate([u for u in order if u in keep], 1):
                m = 1
                while 16 * s * (2 * m) ** 2 <= j:
                    m *= 2
                assert m == 1 or 16 * s * m * m <= j
                bias[i] = max(bias[i], Q(1, m))
    stats["biased free"] += sum(0 < a < 1 for a in bias)
    # ln(2) > 2/3, so 1536 log2(D) < 48^2 ln(D).
    for _ in range(200):
        e = [
            -1 if rng.randrange(2 * z.denominator) < z.denominator + z.numerator else 1
            for z in bias
        ]
        passed = True
        for order in (order1, order2):
            z = (0,) * d
            for j, i in enumerate(order, 1):
                z = add(z, mul(e[i], u[i]))
                if norm(z) ** 2 > 1536 * j * s or dot(g, z) * D**8 > j:
                    passed = False
        if passed:
            return [a * b for a, b in zip(e, seeds)]
    raise AssertionError("failed crossing checks")


def paired_stream(stream, prescribed=None):
    d, n = len(stream[0]), len(stream)
    pending = {}
    pairs = []
    for j, v in enumerate(stream):
        key = min(v, mul(-1, v))
        if key in pending:
            pairs.append((pending.pop(key), j))
        else:
            pending[key] = j
    pairs.extend((i, n) for i in pending.values())
    if prescribed is not None:
        pairs = prescribed
        assert sorted(j for pair in pairs for j in pair) == list(range(n))
        assert all(add(stream[a], stream[b]) == (0,) * d for a, b in pairs)
    change = [0] * (n + 1)
    for i, j in pairs:
        change[i] += 1
        change[j] -= 1
    active, count = 0, []
    for val in change[:n]:
        active += val
        count.append(active)
    w = max(count)
    D = 1 << (1 + d + w).bit_length()
    H = (2 * w).bit_length()
    p = 2 * bin_of(D)
    signs = [0] * n
    zero = (0,) * d
    contributions = [[] for _ in range(n)]
    used = set()

    def node(lo, hi, depth, ids, marks, ancestors):
        if lo >= hi:
            assert not ids
            return
        epoch = depth // H
        if depth % H == 0:
            assert not marks
            marks = sorted({t for _, a, b, _ in ancestors for t in (a, b) if lo < t < hi})
            assert len(marks) <= 2 * w
        stats["marked nodes"] += int(bool(marks))
        pivot = marks[len(marks) // 2] if marks else (lo + hi) // 2
        earlier = [(a, b, v) for k, a, b, v in ancestors if k + 1 < epoch]
        assert all(not (lo < a < hi or lo < b < hi) for a, b, _ in earlier)
        base = total([v for a, b, v in earlier if a <= lo < b], d)
        g = direction(base, p)
        stats["older gradients"] += int(norm(g) > 0)
        assert all(lo <= a < b <= hi for a, b in ids)
        here = [(a, b) for a, b in ids if a <= pivot < b]
        assert len(here) <= w
        nextanc = list(ancestors)
        if here:
            eps = size_sensitive(here, [stream[a] for a, b in here], g, D)
            for (a, b), e in zip(here, eps):
                assert (a, b) not in used
                used.add((a, b))
                signs[a] = e
                if b < n:
                    signs[b] = -e if stream[b] == stream[a] else e
                nextanc.append((epoch, a, b, mul(e, stream[a])))
            for t in range(lo, hi):
                cur = [mul(e, stream[a]) for (a, b), e in zip(here, eps) if a <= t < b]
                if cur:
                    z = total(cur, d)
                    assert dot(g, z) * D**8 <= len(cur)
                    assert norm(z) ** 2 <= 1536 * len(cur) * bin_of(D)
                    prior = contributions[t]
                    assert total([v for k, v, r in prior if k // H + 1 < epoch], d) == base
                    assert all(k >= depth - 2 * H for k, v, r in prior if k // H + 1 >= epoch)
                    prior.append((depth, z, len(cur)))
        for left_cut, right_cut in ((lo, pivot), (pivot + 1, hi)):
            keep = [m for m in marks if left_cut < m < right_cut]
            assert len(keep) * 2 <= len(marks)
            todo = [(a, b) for a, b in ids if left_cut <= a and b <= right_cut]
            relevant = [h for h in nextanc if h[1] < right_cut and h[2] > left_cut]
            node(left_cut, right_cut, depth + 1, todo, keep, relevant)

    node(0, n, 0, pairs, [], [])
    assert len(used) == len(pairs) and set(signs) <= {-1, 1}
    z = zero
    for t, (v, e) in enumerate(zip(stream, signs)):
        z = add(z, mul(e, v))
        assert z == total([u for j, u, r in contributions[t]], d)
        assert sum(r for j, u, r in contributions[t]) == count[t]
        # Check the summed potential estimate using actual increment
        # norms in place of their upper bounds, with the stated Hessian bound.
        row = [(j, norm(u)) for j, u, _ in contributions[t]]
        squares = sum(a * a for _, a in row)
        pairsum = sum(a * b for j, a in row for i, b in row if j - 2 * H <= i < j)
        assert pairsum <= 2 * H * squares
        assert squares <= 1536 * bin_of(D) * count[t]
        assert D**8 * norm(z) ** 2 <= 4 * w * count[t] + 2 * (p - 1) * D**8 * (
            squares + 2 * pairsum
        )
        # A sufficient rational test for the final bound since log(2) > 2/3.
        assert 27 * norm(z) ** 2 <= 400**2 * w * (2 * bin_of(D)) ** 3
    return (w, signs) if prescribed is not None else w


def check_pairs():
    for d in (2, 4, 8):
        H = hadamard(d)
        assert paired_stream(H + H[::-1]) == d
        assert paired_stream(H + [mul(-1, u) for u in H]) == d
        assert paired_stream([v for v in H for _ in (1, 2)]) == 1
        # One very long interval plus short pairs extending across many epochs.
        vs = [H[0]] + [H[1]] * 2050 + [H[0]]
        assert paired_stream(vs) == 2
        vs = [mul(rng.choice([-1, 1]), rng.choice(H)) for _ in range(513)]
        assert paired_stream(vs) <= d
    assert stats["marked nodes"] > 0 and stats["older gradients"] > 0
    paired_stream([(rt / 2, 1), (1, 0), (-rt / 2, -1), (1, 0), (0, rt / 3)])
    # A large crossing family with genuinely biased, random signs.
    n = 1200
    ints = [(i, n + ((i * 17) % n) + 1) for i in range(n)]
    vs = [(1, (-1) ** i, (i % 3) - 1) for i in range(n)]
    e = size_sensitive(ints, vs, (1, 0, 0), 2048)
    assert stats["biased free"] and sum(e) <= 0
    # Tiny errors can persist after closing approximate pairs.
    eps = rt / 4096
    word = [(1, 0), (1, eps)] * 123
    assert norm(total([mul((-1) ** j, v) for j, v in enumerate(word)], 2)) == 123 * eps
    print("PASS  Open pairs, epoch marks and inherited gradients, biased 1,200-interval test")


def check_weighted_pairs():
    """Dyadic classes for alpha=1 and 3/2. Exact powers via even exponents."""
    extras = [(rt / 3, 1), (1, -rt / 4), (0, rt / 8), (-1, -1), (1, 0)]
    best = min(product((-1, 1), repeat=len(extras)), key=lambda s: peak(extras, s))
    assert peak(extras, best) == sign_dp(extras)
    for depth in (3, 7, 11):
        # Open all the pairs before closing any. Leave a singleton in
        # each class. Dummy closes after the last real cut cost no more.
        a = [i for i in range(depth) for _ in range(2 ** min(i, 7))]
        keys = [(i, j) for j, i in enumerate(a)]
        singles = [(i, len(a) + i) for i in range(depth)]
        columns = {
            k: (Q(1, 4 ** k[0]), (-1) ** k[1] * rt / (2 * 4 ** k[0])) for k in keys + singles
        }
        stream = [(k, 1) for k in keys + singles] + [(k, -1) for k in keys[::2] + keys[1::2]]
        for i in range(len(extras)):
            stream.insert(i * (len(stream) // len(extras)), (None, i))
        vs = [extras[s] if k is None else mul(s, columns[k]) for k, s in stream]
        out = [best[s] if k is None else 0 for k, s in stream]
        cap = peak(extras, best)
        loads = [sum(Q(1, z ** k[0]) for k in keys + singles) for z in (4, 8)]
        assert all(1 <= h <= 4 for h in loads)
        for i in range(depth):
            ids = [j for j, (k, s) in enumerate(stream) if k is not None and k[0] == i]
            # Each normalized nonzero column has norm 1.
            word = [mul(4**i, vs[j]) for j in ids] + [mul(-(4**i), columns[singles[i]])]
            assert all(norm(v) == 1 for v in word)
            ends = defaultdict(list)
            for r, j in enumerate(ids):
                ends[stream[j][0]].append(r)
            ends[singles[i]].append(len(ids))
            w, signs = paired_stream(word, list(ends.values()))
            assert w == a.count(i) + 1
            assert w <= 4**i * loads[0] and w <= 8**i * loads[1]
            for j, e in zip(ids, signs):
                out[j] = e
            cap += div(peak(word, signs), 4**i)
        assert all(out) and peak(vs, out) <= cap
        assert len(keys) + len(singles) >= 2 ** min(depth, 7)
    print("PASS  Dyadic weighted overlaps, unmatched singles and interleaved exceptions")


def check_survival():
    # Count the two monotone sign events exactly. Vary the second permutation.
    harris = 0
    for c in [(1, 1, 1, 1, 1, 1), (1, 2, 4, 8, 16, 32), (12, 2, 15, 3, 2, 1), (1, 1, 8, 1, 1, 1)]:
        n = len(c)
        signed = [tuple(x * y for x, y in zip(e, c)) for e in product((-1, 1), repeat=n)]

        def good(perm, signed=signed):
            out = set()
            for j, v in enumerate(signed):
                t = 0
                for i in perm:
                    t += v[i]
                    if t > 0:
                        break
                else:
                    out.add(j)
            return out

        base = good(range(n))
        for perm in permutations(range(n)):
            other = good(perm)
            assert len(other & base) * 2**n >= len(base) * len(other)
            harris += 1
    # Reserve calculation for a short first-passage block, with a large last term.
    blocks = 0
    for c in product((1, 2, 4, 11), repeat=6):
        R = 32
        v = 0
        n = 0
        for x in c:
            n += 1
            v += x * x
            if 64 * v >= R * R:
                break
        if 64 * v < R * R:
            continue
        assert 64 * (v - c[n - 1] ** 2) < R * R
        cnt, neg, fourth = 0, 0, 0
        for signs in product((-1, 1), repeat=n):
            z, mx = 0, 0
            for j in range(n):
                mx = max(mx, abs(z))
                z += signs[j] * c[j]
            fourth += z**4
            if z <= 0 and 4 * z * z >= v:
                neg += 1
                if mx <= R:
                    assert -z * 16 >= R
                    cnt += 1
        assert fourth <= 2**n * 3 * v * v
        assert neg * 32 >= 3 * 2**n and cnt * 64 >= 5 * 2**n
        blocks += 1
    print("PASS ", harris, "Harris inequalities and", blocks, "scalar first-passage tests")


def interval_schedule(vs, ms):
    """Main proof, Section 4. Sign adjacent pairs by the marked tree, all events at once."""
    d = len(vs[0])
    D = 1 << (1 + d + len(vs)).bit_length()
    L = D * D
    events = [(i, j) for i, m in enumerate(ms) for j in range(m)]
    candidates = [slots(i, j, ms[i], D) for i, j in events]
    q, actual_cost = L, Q(len(ms), L)
    while q > 1:
        flat = sorted(
            (t, row, r) for row, times in enumerate(candidates) for r, t in enumerate(times)
        )
        assert len({t for t, _, _ in flat}) == len(events) * q
        rank = {(row, r): a for a, (_, row, r) in enumerate(flat)}
        impulses = [None] * len(flat)
        pairs = []
        end = [-1] * len(vs)
        for row, (i, _) in enumerate(events):
            for r in range(0, q, 2):
                a, b = rank[row, r], rank[row, r + 1]
                assert end[i] < a < b
                end[i] = b
                pairs.append((a, b))
                impulses[a], impulses[b] = vs[i], mul(-1, vs[i])
        w, signs = paired_stream(impulses, pairs)
        assert w <= len(ms)
        # Check the actual step functions against all signed intervals. A
        # candidate's old mass is 1/q, and its new mass is either 0 or 2/q.
        new = [[] for _ in events]
        change, z = (0,) * d, (0,) * d
        largest = 0
        for a, (t, row, r) in enumerate(flat):
            i, _ = events[row]
            # A zero column equals its own negative. The interval sign at
            # the earlier endpoint still selects exactly one of the two slots.
            first = rank[row, r - (r % 2)]
            keep = signs[first] == (1 if r % 2 == 0 else -1)
            if keep:
                new[row].append(t)
            change = add(change, mul(2 * int(keep) - 1, vs[i]))
            z = add(z, mul(signs[a], impulses[a]))
            assert z == change
            largest = max(largest, norm(z))
        assert not norm(z)
        actual_cost += div(largest, q)
        q //= 2
        candidates = new
        assert all(len(z) == q for z in candidates)
        stats["global rounds"] += 1
    result = sorted((slots_row[0], i) for slots_row, (i, j) in zip(candidates, events))
    W = total([mul(m, u) for m, u in zip(ms, vs)], d)
    used, z = [0] * len(ms), (0,) * d
    worst = 0
    for t, i in result:
        for before in (True, False):
            if not before:
                used[i] += 1
                z = add(z, vs[i])
            assert all(abs(c - m * t) <= 1 for c, m in zip(used, ms))
            worst = max(worst, norm(sub(z, mul(t, W))))
    assert used == ms and z == W and worst <= actual_cost
    return result, actual_cost, worst


def check_exits():
    # Count walks by (position, prior crossing) in integer units.
    # A uniform rescaling of the reserve and all steps leaves the tests unchanged.
    blocks = 0
    for r in (80, 96, 128):
        for last in (1, r, 10**90):
            v = (r // 8) ** 2 - 1
            law = {(0, False): 1}
            for _ in range(v):
                nxt = Counter()
                for (x, hit), count in law.items():
                    for y in (x - 1, x + 1):
                        nxt[y, hit or abs(y) > r] += count
                law = nxt
            bad = sum(n for (x, hit), n in law.items() if hit)
            assert sum(law.values()) == 2**v
            assert 0 < bad * 64 <= 2**v
            V = v + last * last
            good = fourth = 0
            for (x, hit), count in law.items():
                for z in (x - last, x + last):
                    fourth += count * z**4
                    if not hit and z < 0 and 4 * z * z >= V:
                        assert -16 * z >= r
                        good += count
            assert 64 * good >= 5 * (2 ** (v + 1)) and fourth <= 3 * V**2 * (2 ** (v + 1))
            blocks += 1
    # All pairs of orders up to relabeling with all binary weight profiles.
    # Bitsets index all signings; no independence assumption for the two orders.
    n = 6
    tests = 0
    for weights in product((1, 2**32), repeat=n):
        down = [0] * (1 << n)
        for i, signs in enumerate(product((-1, 1), repeat=n)):
            totals = [0]
            for c, e in zip(weights, signs):
                totals += [x + c * e for x in totals]
            for m, z in enumerate(totals):
                if z <= 0:
                    down[m] |= 1 << i

        def event(order, down=down):
            ok, first = down[0], 0
            for j in order:
                first |= 1 << j
                ok &= down[first]
            return ok

        a = event(range(n))

        def count(z):
            return bin(z).count("1")  # Python 3.8 has no int.bit_count().

        for order in permutations(range(n)):
            b = event(order)
            assert count(a & b) * (1 << n) >= count(a) * count(b)
            tests += 1
    print(
        f"PASS  {blocks} long blocks with positive-probability proper-prefix exits, {tests} Harris tests"
    )


def check_wide():
    # A single crossing. Every active prefix in each order is checked, even
    # prefixes inside ties. For D=2^18 the tiny threshold is 2^-144.
    m = 1 << 17
    D = 1 << (m + 4).bit_length()
    assert D == 1 << 18
    # Each integer coordinate represents that integer times sqrt(2)/scale.
    # Use g = (1,0,0). Each order can be realized by distinct interval ends.
    scale = 1 << 230
    hi = isqrt(scale**2 // 2)
    edge = hi // D**8
    assert 2 * (edge * D**8) ** 2 < scale**2 < 2 * ((edge + 1) * D**8) ** 2
    palette = (edge, edge + 1, 1, hi, hi // 8, hi - 1, 0)
    # Two copies of the same vector, signs -,+. Endpoints in each
    # of the two orders are separated by a long run of distinct pairs.
    # Blocks contain 64 negative and then 64 positive signs.
    # The second order permutes blocks and within-block pairs.
    B = 64
    blocks = m // (2 * B)
    cmax = 0
    for rev in (0, 1):
        z = [0, 0, 0]
        r = 0
        seen = bytearray(m)
        for b in range(blocks):
            group = (517 * b + 41) % blocks if rev else b
            for e in (-1, 1):
                for k in range(B):
                    j = group * B + ((19 * k + 1) % B if rev else k)
                    index = 2 * j + int(e == 1)
                    assert not seen[index]
                    seen[index] = 1
                    v = (palette[j % len(palette)], hi, ((j % 3) - 1) * hi)
                    z = [a + e * t for a, t in zip(z, v)]
                    r += 1
                    assert z[0] <= 0 and 2 * norm(z) ** 2 <= 800 * r * 18 * scale**2
                    cmax = max(cmax, norm(z))
                if e == -1 and b == 0:
                    # Reversing this signing keeps every norm but fails the projection.
                    assert 2 * (-z[0] * D**8) ** 2 > (r * scale) ** 2 and z[0] < 0
            assert not any(z)
        assert r == m and all(seen)
    # Negative controls. All negative passes both scalar orders but fails
    # A=48 in the crossing lemma, even using ln D < log2 D. Flipping all signs
    # preserves the norm yet violates the scalar test at the first block.
    assert 2 * (m * hi) ** 2 > 48**2 * m * 18 * scale**2
    assert cmax == B * hi
    assert 2 * (hi * D**8) ** 2 > (B * scale) ** 2
    print("PASS ", m, "crossing intervals in two orders, both negative controls rejected")


def check_hessians():
    # Clear the positive factor A^(2/p-2) from the Hessian. Check the
    # mixed and diagonal estimates after raising to the integer p/2.
    tests = 0
    for p in (2, 4, 6, 8, 10, 16, 24, 32):
        d = min(13, 1 << (p // 2))
        basis = [tuple(int(i == j) for j in range(d)) for i in range(d)]
        choices = basis[:3] + [
            (1,) * d,
            tuple((-1) ** j for j in range(d)),
            tuple(2 ** (6 * j) - 3 for j in range(d)),
        ]
        for x in choices:
            A = sum(t**p for t in x)
            assert A > 0
            a = tuple(t ** (p - 1) for t in x)
            assert sum(map(abs, a)) ** (p // 2) <= (2 * norm(x)) ** (p // 2) * A ** (p // 2 - 1)

            def form(y, z, p=p, x=x, a=a, A=A):
                diagonal = sum(t ** (p - 2) * v * w for t, v, w in zip(x, y, z))
                return (p - 1) * A * diagonal - (p - 2) * dot(a, y) * dot(a, z)

            for y, z in product(choices, repeat=2):
                b = form(y, z)
                assert form(y, y) >= 0 and b * b <= form(y, y) * form(z, z)
                assert abs(b) ** (p // 2) <= (2 * (p - 1) * norm(y) * norm(z)) ** (p // 2) * A ** (
                    p - 1
                )
                tests += 1
    print(f"PASS  {tests} exact Hessian tests for eight even powers from 2 to 32")


def check_atoms():
    """Closed, open and mixed endpoints, empty sets, rays and point intervals."""
    ends = [-2, 0, 2, 5]
    cuts = [ends[0] - 1]
    for i, x in enumerate(ends):
        cuts.extend((x, Q(x + ends[i + 1], 2) if i + 1 < len(ends) else x + 1))
    assert len(cuts) == 2 * len(ends) + 1
    intervals = {}
    for i, j in product(range(-1, len(ends)), range(len(ends) + 1)):
        if i > j:
            continue
        for left, right in product((False, True), repeat=2):
            ids = [
                r
                for r, t in enumerate(cuts)
                if (i < 0 or t > ends[i] or (left and t == ends[i]))
                and (j == len(ends) or t < ends[j] or (right and t == ends[j]))
            ]
            if ids:
                assert ids == list(range(ids[0], ids[-1] + 1))
                intervals[i, j, left, right] = ids
            else:
                assert i == j and not (left and right)
    assert intervals[1, 2, True, True][0] < intervals[1, 2, False, True][0]
    assert intervals[1, 2, True, False][-1] < intervals[1, 2, True, True][-1]
    for pivot in range(len(cuts)):
        cross = [ids for ids in intervals.values() if pivot in ids]
        for t in range(len(cuts)):
            order = sorted(cross, key=lambda a: a[0] if t <= pivot else -a[-1])
            assert [t in ids for ids in order] == sorted([t in ids for ids in order], reverse=True)
    print("PASS  Endpoint atoms, gaps, rays and both crossing orders")


if __name__ == "__main__":
    check_floating()
    check_atoms()
    check_exits()
    check_hessians()
    check_wide()
    check_coupling()
    check_survival()
    check_intervals()
    check_smooth()
    check_schedules()
    check_pipeline()
    check_cuts()
    check_packet_failures()
    check_splits()
    check_pairs()
    check_pipeline(interval_schedule)
    print("PASS ", stats["global rounds"], "global adjacent-pair thinning rounds")
    check_weighted_pairs()
    assert stats["classes"] >= 62 and stats["global rounds"] > 0
    print("PASS ", stats["classes"], "within-class floating-variable orders in both runs")
    print("ALL FINITE CHECKS PASSED")
