#!/usr/bin/env python3
"""Deterministic finite checks for the trilinear Hilbert transform estimates.

The projection, counting, and exponent tests use exact arithmetic. One
supplementary example also evaluates finite Fourier sums in double precision.
No finite test proves a uniform analytic estimate or a limiting argument.
"""
from cmath import exp as cexp
from fractions import Fraction as F
from collections import Counter, defaultdict
from itertools import combinations, permutations, product
from math import comb, factorial, fsum, gcd, isqrt, pi, sin, sqrt
from random import Random


def check(condition, label):
    if not condition:
        raise AssertionError(label)


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def sub(x, y):
    return tuple(a-b for a, b in zip(x, y))


def add_all(rows, n):
    out = [0]*n
    for row in rows:
        for j, x in enumerate(row):
            out[j] += x
    return tuple(out)


def gram_projection(f, rows):
    basis = []
    for row in rows:
        for w in basis:
            a = F(dot(w, row), dot(w, w))
            row = sub(row, tuple(a*t for t in w))
        check(dot(row, row) > 0, "dependent augmented columns")
        basis.append(row)
    p = add_all((tuple(F(dot(f, w), dot(w, w))*t for t in w)
                 for w in basis), len(f))
    check(all(dot(sub(f, p), w) == 0 for w in rows), "refit equations")
    return p


def binary(n):
    end = n
    while end:
        width = end & -end
        yield (end-width, end)
        end -= width


def test_binary():
    for n in range(257):
        blocks = list(binary(n))
        check(sorted(i for a, b in blocks for i in range(a, b)) == list(range(n)),
              "prefix cover")
        check(len({b-a for a, b in blocks}) == len(blocks), "binary lengths")
        check(all(a % (b-a) == 0 for a, b in blocks), "alignment")


def tree_projection():
    # The scalar sample followed by four private coordinates per site.
    n, w = 16, 5
    zero = (0,)*(n*w)
    f = tuple((7*(i//w)+3) % 13-6 if i % w == 0 else 0 for i in range(n*w))
    born = (0, 1, 1, 3)
    weights = (F(1), F(1, 2), F(2, 3), F(1, 4))

    def interval(I):
        r = n >> I[0]
        return range(r*I[1], r*(I[1]+1))

    def restrict(v, I):
        return tuple(t if i//w in interval(I) else 0 for i, t in enumerate(v))

    def norm2(v, I):
        u = restrict(v, I)
        return dot(u, u)

    def project(I):
        rows = []
        for label in range(4):
            if born[label] > I[0]:
                continue
            row = list(zero)
            for x in interval(I):
                branch = x // (n >> born[label])
                row[w*x] = F(((label+3)*x+5*branch+2) % 7-3, 3)
                row[w*x+1+label] = weights[label]
            rows.append(tuple(row))
        return gram_projection(restrict(f, I), rows)

    cells = [(s, j) for s in range(5) for j in range(1 << s)]
    p = {I: project(I) for I in cells}
    direct = [add_all((p[s, j] for j in range(1 << s)), n*w) for s in range(5)]
    for I in cells:
        start = I[0]
        check(restrict(direct[start], I) == p[I], "subroot consistency")
        check(norm2(direct[start], I) <= norm2(f, I), "local contraction")
        for delay in range(6):
            charge = sum(norm2(sub(direct[min(4, s+delay)], direct[s]), I)
                         for s in range(start, 5))
            check(charge <= delay*norm2(f, I), "delayed energy at every subroot")

    # Asynchronous uses on unequal branches, with some cells terminal.
    partitions = [
        [(0, 0)],
        [(2, 0), (2, 1), (1, 1)],
        [(2, 0), (3, 2), (3, 3), (2, 2), (2, 3)],
        [(2, 0), (3, 2), (4, 6), (4, 7), (2, 2), (3, 6), (3, 7)]]
    z = [zero]
    for part in partitions:
        check(sorted(x for I in part for x in interval(I)) == list(range(n)),
              "spatial partition")
        z.append(add_all((p[I] for I in part), n*w))
    inc = [sub(v, u) for u, v in zip(z, z[1:])]
    check(all(dot(u, v) == 0 for u, v in combinations(inc, 2)), "nested increments")
    family = set()
    for end in range(1, len(z)):
        blocks = list(binary(end))
        family.update(blocks)
        check(add_all((sub(z[b], z[a]) for a, b in blocks), n*w) == z[end],
              "time lift")
    check(sum(dot(sub(z[b], z[a]), sub(z[b], z[a])) for a, b in family)
          <= len(inc).bit_length()*dot(f, f), "time energy")
    check(any(dot(d, d) for d in inc[1:]), "nonzero updates")


def groups(values, threshold):
    order = sorted(values, key=lambda v: (values[v], v))
    ans = []
    for j, v in enumerate(order):
        if j == 0 or values[v]-values[order[j-1]] > threshold:
            ans.append(set())
        ans[-1].add(v)
    return [frozenset(s) for s in ans]


def refines(P, C):
    return all(any(U <= V for V in C) for U in P)


def rank(U):
    return len(U).bit_length()-1


def test_graphs():
    rng = Random(17)
    counts = Counter()
    for coord in (1, 2):
        for trial in range(50):
            values, old, discarded = {}, [], Counter()
            for s in range(8):
                scale = 64**(coord*s)
                for _ in range(5):
                    k = len(values)
                    values[k] = rng.randint(-14, 14)*scale+rng.randint(-3, 3)
                P = groups(values, F(scale, 4))
                C = groups(values, 4*scale)
                check(refines(P, C) and refines(old, P), "two nesting inclusions")
                for V in C:
                    children = [U for U in P if U <= V]
                    check(sum(rank(U) == rank(V) for U in children) <= 1,
                          "rank survivor")
                    for U in children:
                        if rank(U) < rank(V):
                            discarded.update(U)
                            counts['discard'] += 1
                        else:
                            counts['keep'] += 1
                for t in range(3):
                    local = {v: x for v, x in values.items() if v % 3 == t}
                    A = groups(local, F(scale, 4))
                    B = groups(local, 4*scale*len(values)**2)
                    check(refines(A, P) and refines(A, B), "local rule")
                    keep = [U for U in A if any(U <= V and rank(U) == rank(V)
                                                for V in B)]
                    for V in C:
                        check(sum(bool(U & V) for U in keep) <= 1, "local uniqueness")
                old = C
            check(max(discarded.values(), default=0) <= len(values).bit_length(),
                  "rank charges")
    check(min(counts['discard'], counts['keep']) > 0, "rank sample")
    P, C = [{1, 2}, {3}], [{1}, {2, 3}]
    check(not refines(P, C) and refines(C, [{1, 2, 3}]), "missing same-time edge")

    # At a repeated pair the third label has to move to a larger rank.
    vals, ranks = {}, []
    for t in range(6):
        scale = 1024**t
        for j in range(2**t):
            vals[t, j] = scale
        P, C = groups(vals, F(scale, 64)), groups(vals, 4*scale)
        check(len(C) == 1, "common current group")
        live = [U for U in P if rank(U) == rank(C[0])]
        check(len(live) == 1 and (t, 0) in live[0], "repeated-pair survivor")
        ranks.append(rank(live[0]))
    check(ranks == list(range(6)), "third-coordinate rank growth")


def phases_and_forms():
    d = (-1, 3, -3, 1)
    for i in range(4):
        pos = [j for j in range(4) if j != i]
        for power in (1, 2):
            check(sum(d[j]*(j-i)**power for j in pos) == 0, "anchored kernel")
        for j, l in combinations(pos, 2):
            check((j-i)*(l-i)**2 != (l-i)*(j-i)**2, "rank two")
        for u, t in product(range(-3, 4), repeat=2):
            alpha, beta = (2, -4, 1, 5), (-3, 2, 3, 7)
            q = sum(alpha[j]*(u+(j-i)*t)**2+beta[j]*(u+(j-i)*t) for j in pos)
            a = sum(alpha[j]*(j-i)**2 for j in pos)
            b = sum(2*alpha[j]*(j-i) for j in pos)
            c = sum(beta[j]*(j-i) for j in pos)
            check(q == a*t*t+(b*u+c)*t+sum(alpha[j]*u*u+beta[j]*u for j in pos),
                  "row phase")
            check(sum(d[j]*(u+(j-i)*t)**2 for j in range(4)) == 0,
                  "joint demodulation")
    for a, b, z, y in product(range(-2, 3), repeat=4):
        check(a*y*y+b*y == (b+2*a*z)*y-a*z*z+a*(y-z)**2, "frozen tangent")

    # A nonsymmetric base array and all four finite directional differences.
    w = {(1, 2): 3, (2, -1): -2, (0, 0): 5}
    for i in range(4):
        v = defaultdict(int)
        for (x, t), a in w.items():
            v[x-i, t+1] += a
            v[x, t] -= a
        w = v
    check(any(w.values()), "nonzero kernel")
    for i in range(4):
        marg = defaultdict(int)
        for (x, t), a in w.items():
            marg[x+i*t] += a
        check(not any(marg.values()), "marginal")

    rng = Random(503)
    def form(f):
        return sum(a*f[0][x]*f[1][x+t]*f[2][x+2*t]*f[3][x+3*t]
                   for (x, t), a in w.items())
    seen = set()
    for mask in range(16):
        Y = [{x: rng.randint(-5, 5) for x in range(-20, 25)} for _ in range(4)]
        E = [{x: rng.randint(-3, 3) if mask >> j & 1 else 0
              for x in range(-20, 25)} for j in range(4)]
        G = [{x: a-E[j][x] for x, a in Y[j].items()} for j in range(4)]
        value = form(G)+sum(form([E[j] if j == i else G[j] for j in range(4)])
                            for i in range(4))
        for n in range(2, 5):
            for I in combinations(range(4), n):
                m = form([E[j] if j in I else Y[j] for j in range(4)])
                if m:
                    seen.add(n)
                value += (-1)**n*(n-1)*m
        check(value == form(Y), "full-pair restoration")
    check(seen == {2, 3, 4}, "all orders exercised")


def core(edges, vertices, minimum):
    alive = set(vertices)
    while True:
        degrees = Counter(x for e in edges if set(e) <= alive for x in e)
        low = {x for x in alive if degrees[x] < minimum}
        if not low:
            return alive
        alive.difference_update(low)


def components(vertices, edges, seeds):
    adj = {v: set() for v in vertices}
    for e in edges:
        for v in set(e) & seeds:
            a, b = sorted(set(e)-{v})
            adj[a].add(b)
            adj[b].add(a)
    remaining = set(vertices)
    out = []
    while remaining:
        stack = [min(remaining)]
        U = set(stack)
        while stack:
            for v in adj[stack.pop()] - U:
                stack.append(v)
                U.add(v)
        remaining -= U
        out.append(U)
    return out


def check_peeling():
    rng = Random(947)
    for n in range(3, 12):
        V = set(range(3*n))
        edges = [(a, b+n, (a+b) % n+2*n) for a, b in product(range(n), repeat=2)]
        check(max(Counter(p for e in edges for p in combinations(e, 2)).values()) == 1,
              "pair multiplicity")
        for minimum in (1, 2, n//2+1, n):
            rng.shuffle(edges)
            prev, flags, used, lost = set(), set(), [], []
            for i in range(0, len(edges), 4):
                batch = edges[i:i+4]
                used += batch
                cur = core(used, V, minimum)
                check(prev <= cur, "increasing cores")
                newcomers = cur-prev
                check(not flags & newcomers, "repeated flag")
                flags |= newcomers
                for e in batch:
                    if not set(e) <= cur:
                        lost.append(e)
                    else:
                        check(set(e) <= prev or set(e) & newcomers, "join-time cover")
                prev = cur
            check(len(lost) <= minimum*len(V) and flags == V, "peeling budget")

    n = 32
    V = set(range(3*n))
    E = [(a, b+n, 2*n+(a+b) % n) for a, b in product(range(n), repeat=2)]
    minimum, seeds = 24, set()
    while True:
        small = [U for U in components(V, E, seeds) if len(U)*2 < minimum]
        if not small:
            break
        touch = Counter()
        for U in small:
            v = min(U)
            options = set()
            for e in E:
                if v in e and len(U & set(e)) == 1:
                    options |= set(e)-{v}
            check(2*len(options) >= minimum and not options & seeds, "seed choices")
            touch.update(options)
        new, count = max(touch.items(), key=lambda item: item[1])
        check(2*len(V)*count >= minimum*len(small), "averaging")
        seeds.add(new)
        after = [U for U in components(V, E, seeds) if len(U)*2 < minimum]
        check(2*(len(small)-len(after)) >= count, "component contraction")

    # Explicit integer path reconstruction for the chosen seeds.
    X = [((j*177+173) % 103)-51 for j in V]
    links = defaultdict(list)
    for e in E:
        for v in set(e) & seeds:
            a, b = sorted(set(e)-{v})
            links[a].append((b, v))
            links[b].append((a, v))
    def unit(i):
        return tuple(int(i == j) for j in range(len(X)))
    for U in components(V, E, seeds):
        r = min(U)
        data = {r: (unit(r), 0)}
        stack = [r]
        while stack:
            a = stack.pop()
            for b, v in links[a]:
                if b not in data:
                    row, err = data[a]
                    data[b] = (tuple(-u-w for u, w in zip(row, unit(v))),
                               X[a]+X[b]+X[v]-err)
                    stack.append(b)
        check(set(data) == U, "component reachability")
        for v, (row, err) in data.items():
            check(dot(row, X)+err == X[v] and sum(map(abs, row)) <= len(U)+1,
                  "coordinate and exact path error")


def det(rows):
    if not rows:
        return 1
    return sum((-1)**i*a*det([row[:i]+row[i+1:] for row in rows[1:]])
               for i, a in enumerate(rows[0]))


def completed_volume():
    # Independent insertions are interleaved with dependent exchanges.
    X = (1, 1000, 10**6, 10**9)
    base = [tuple(int(i == j) for i in range(4)) for j in range(4)]
    future, cur, last = list(base), [], 0
    for i, v in enumerate(base):
        prior = abs(det(cur+future))
        cur.append(future.pop(0))
        check(prior == abs(det(cur+future)) and dot(v, X) > 12*last,
              "completion transfer")
        row = tuple(20*a+(i > 0)*base[0][j] for j, a in enumerate(v))
        check(dot(row, X) > 12*dot(v, X), "lacunary test")
        cur[i] = row
        check(abs(det(cur+future)) == 20*prior, "volume growth")
        last = dot(row, X)


def symmetric_and_skew():
    A = ((F(1, 3), F(-2, 5)), (F(-2, 5), F(3, 2)))
    def form(u, v):
        return dot(u, [dot(row, v) for row in A])
    for i, j in product(range(-3, 4), repeat=2):
        u, n = (F(4, 7), F(-11, 3)), (i, j)
        d = sub(u, n)
        check(2*form(u, d) == form(u, u)+form(d, d)-form(n, n), "symmetric split")
        for k in ((60, 0), (0, 60)):
            m = tuple(a+b for a, b in zip(n, k))
            check((F(form(m, m)-form(n, n), 2)).denominator == 1, "period")
    for m in (16, 25, 49, 100):
        N, H = m*m, m//4
        for a in (F(1, 4*m), F(1, 2*m), F(3, 4*m)):
            for r in range(1, H):
                check(F(r, 2*m) <= 2*a*r <= F(3, 8), "geometric lag")
        for a in (F(-2), F(0), F(1, m), F(12, 7)):
            D = F(1, m)-2*a
            F0 = F(1, m)-a
            check(abs(D) > F(1, 2*m) and 2*abs(F0) <= 3*abs(D), "phase slope")
            for b in (F(-31, 7), F(12), D*N/2):
                threshold = isqrt(m)*(1+abs(D))
                count = sum(abs(D*j-b) <= threshold for j in range(N))
                check(count <= 1+2*threshold/abs(D), "discarded indices")
                j, z = N//3, F(3, 5)
                y = (j+z)/N
                lhs = m*y*z-a*N*N*y*y-b*N*y
                check(lhs == -a*j*j-b*j+F0*z*z+(D*j-b)*z, "chart expansion")


def test_scale_parameters():
    # A finite model for the order of scale and depth choices.
    Q, sigma = F(5, 2), F(1, 1000)
    t, kappa, rho = F(1, 10), F(1, 100), F(1, 25)
    costs = (1-6*t, 1-2*rho-kappa, t/2-2*kappa, rho-kappa)
    check(costs == (F(2, 5), F(91, 100), F(3, 100), F(3, 100)), "end exponents")
    check(2 < Q < 3 and min(costs) > sigma and kappa > 0, "uniform choices")
    for b, d, theta in product((1, 2, 9), (1, 7), (F(1, 100), F(1, 2), F(1))):
        check(b+d+5 > b+d+2 > max(b, d, theta), "log budgets")
        for k in (2, 6, 37):
            check(k**(b+d+5) >= 8*k**(b+d+2), "count room")
            for start, count in ((-130, 0), (-17, 8), (222, 4)):
                check(lensum(start, count) == count, "depth interval")
    for m in (1, 2):
        check(10000*m-2000 > 1002, "fine contains previous coarse")
    check(1000//8 > 100 and 10000-100 > 102, "row and relation gaps")


def lensum(start, count):
    return sum(start <= s < start+count for s in range(start-3, start+count+3))


def matrix_vec(A, x):
    return tuple(dot(row, x) for row in A)


def chart_identities():
    # Exercise genuinely nonsymmetric data, negative frequencies and carries.
    d = (-1, 3, -3, 1)
    C = ((F(1, 2), F(1, 3)), (F(-2, 3), F(1, 7)))
    Ct = tuple(zip(*C))
    def floor(x):
        return tuple(a//1 for a in x)
    def nearest(x):
        return tuple((a+F(1, 2))//1 for a in x)
    def B(x, y):
        return dot(x, matrix_vec(C, y))
    def shift(x, y, c):
        return tuple(a+c*b for a, b in zip(x, y))
    seen = set()
    for a, b, k in product(range(-4, 5), range(-3, 4), range(-1, 2)):
        U, V = (F(19*a, 7), F(-11*b, 5)), (F(-2*b, 3), F(11*a, 5))
        X = [shift(U, V, j) for j in range(4)]
        n = [floor(x) for x in X]
        p, q = [tuple(sum(d[j]*j**l*n[j][i] for j in range(4))
                      for i in range(2)) for l in (0, 1)]
        val = sum(d[j]*B(x, sub(x, n[j])) for j, x in enumerate(X))
        check(val == -B(U, p)-B(V, q), "bounded integer vectors")
        check(max(map(abs, p)) <= 8 and max(map(abs, q)) <= 12, "carry bounds")
        seen.add((p, q))
        inc = (F(42*a)+F(1, 1000), F(42*b)-F(1, 1900))
        h = nearest(inc)
        m = nearest(matrix_vec(Ct, inc))
        gam, gp = sub(inc, h), sub(matrix_vec(Ct, inc), m)
        ni = shift(floor(U), (k, -k), 1)
        left = B(shift(U, inc, 1), shift(sub(U, ni), gam, 1))-B(U, sub(U, ni))
        right = B(U, gam)+dot(m, U)+B(inc, gam)+dot(gp, sub(U, ni))
        check(left-right == -dot(m, ni) and (left-right).denominator == 1,
              "translation identity modulo integers")
        if a == 0 and b == 0:
            check(max(map(abs, gp)) < F(1, 100), "small return")
    check(len(seen) > 10, "nontrivial carry variation")


def shifted_graphs():
    # Finite shifted tests with fractional denominators. The arrays are
    # normalized so 1 corresponds to the scale of the permitted defect.
    for c in (-3, -2, -1, 1, 2, 3):
        for l in range(5):
            for p, q in product(range(-3, 4), repeat=2):
                shift = F(p-q, c*6**(l+1))
                check((shift*6**(l+2)).denominator == 1, "one more mask level")
    check(F(1, 3).denominator != 1, "integer-only shifts miss division")
    rng = Random(719)
    for _ in range(60):
        N = 62
        # Three independent increasing chains of cardinalities.
        sizes = []
        for j in range(3):
            seq = [1]
            for l in range(20):
                seq.append(min(N, seq[-1]*rng.choice((1, 1, 2, 3))))
            sizes.append(seq)
        first = next(l for l in range(20)
                     if all(S[l+1] <= 2*S[l] for S in sizes))
        check(first <= 3*N.bit_length(), "joint growth index")
    # A relation set with many witnesses per name. One selected pair
    # projects to precisely one containing triple of group names.
    triples = [(a, b, (a+b) % 5) for a in range(5) for b in range(5)]
    raw = [(2*a+i, 3*b+j, 4*c+k) for a, b, c in triples
           for i, j, k in product(range(2), range(3), range(4))]
    pairsets = [set() for _ in range(3)]
    slots = list(combinations(range(3), 2))
    for e in raw:
        a, b, c = e[0]//2, e[1]//3, e[2]//4
        i = (a+2*b+c) % 3
        pairsets[i].add(tuple(e[t] for t in slots[i]))
    for e in raw:
        check(sum(tuple(e[t] for t in pos) in pairsets[i]
                  for i, pos in enumerate(slots)) == 1, "pair restriction uniqueness")
    check(all(pairsets), "all assigned positions")


def period_counts():
    # The geometric implication behind the occupation drop.
    for n in (4, 8, 12, 16, 32):
        for misses in range(min(n//4, 4)):
            for missing in combinations(range(n), misses):
                used = set(range(n))-set(missing)
                check(4*len(used) > 3*n, "occupancy")
                for lag in range(n//4+1):
                    check(any(x+lag in used for x in used), "missing integer lag")
    # Exact contraction with equality at 3/4 in a quaternary tree.
    cells = {0}
    for step in range(1, 8):
        cells = {4*x+i for x in cells for i in range(3)}
        check(F(len(cells), 4**step) == F(3, 4)**step, "geometric loss")
    # A weighted Abel sum model of the row tail.
    for power in range(5):
        for start in (1, 3, 19):
            rhs = sum(F((start+j+1)**power, 2**(start+j)) for j in range(50))
            lhs = sum(F((start+j+1)**power-(start+j)**power, 2**(start+j))
                      for j in range(50))
            check(0 <= lhs <= rhs, "threshold tail")
    for slack in (F(1, 4), F(1, 30), F(1, 100)):
        check(1-3*(F(1, 3)-slack) == 3*slack > slack, "arbitrary-column range")


def conversion_checks():
    # Exact unwrapped phases, including negative c and powers of 3.
    theta = (F(7, 5), F(-4, 11))
    C = ((F(-2, 3), F(3, 8)), (F(5, 7), F(1, 4)))
    alpha, beta = F(3, 17), F(-7, 13)
    def mv(a, x):
        return tuple(a*j for j in x)
    def plus(x, y):
        return tuple(a+b for a, b in zip(x, y))
    def nearest(x):
        return tuple((a+F(1, 2))//1 for a in x)
    def phase(y, n):
        z = mv(y, theta)
        return alpha*y*y+beta*y+dot(z, matrix_vec(C, sub(z, n)))
    for v, y, c in product((F(2, 11), F(-81, 5), F(131, 7)), (F(1, 3), F(5, 8)),
                           (-3, -2, -1, 0, 1, 2, 3)):
        delta = mv(v, theta)
        dual = matrix_vec(tuple(zip(*C)), delta)
        h, m0 = nearest(delta), nearest(mv(F(1, 3), dual))
        m = mv(3, m0)
        gam, gp = sub(delta, h), sub(dual, m)
        rho = 2*alpha*v+dot(theta, plus(matrix_vec(C, gam), m))
        const = alpha*(c*v)**2+beta*c*v+c*c*dot(dual, gam)
        n = (-3, 4)
        z = sub(mv(y, theta), n)
        err = phase(y+c*v, plus(n, mv(c, h)))-phase(y, n)-c*rho*y-const-c*dot(gp, z)
        check(err == -c*dot(m, n) and err.denominator == 1, "chart transport")
        for power in (-3, -1, 1, 3):
            scaled = 2*(alpha*power/3)*v+dot(theta, plus(
                mv(F(power, 3), matrix_vec(C, gam)), mv(power, m0)))
            check(scaled == rho*power/3, "normalized transport along edge")
        # Exact cancellation by the inverse transformed cutoff.
        next_z = plus(z, gam)
        check(sub(next_z, gam) == z and dot(gp, z)-dot(gp, sub(next_z, gam)) == 0,
              "inverse translation of amplitude")
    # Verify the finite random-sampling squared error for independent samples.
    values = [F(1), F(-1), F(1, 2)]
    probabilities = [F(1, 6), F(1, 2), F(1, 3)]
    mean = dot(values, probabilities)
    var = dot([(v-mean)**2 for v in values], probabilities)
    for n in range(1, 6):
        loss = F(0)
        for path in product(range(3), repeat=n):
            prob = F(1)
            for v in path:
                prob *= probabilities[v]
            loss += prob*(sum(values[v] for v in path)/n-mean)**2
        check(loss == var/n <= F(1, n), "finite sampling identity")


def chain_checks():
    weights = (-1, 3, -3, 1)
    for J in (1, 2, 6, 40, 1000):
        m = 1 << J
        for l in sorted({0, J//2, J-1}):
            B, A = m*m*(1 << l), F(m, 1 << l)
            for i, j in product((-1, 0, 1), repeat=2):
                u, v = F(1, 3)+F(i, 5000), F(j, 10000)
                x, t = (23+u)/B, (-4+v)/B
                y = [x+r*t for r in range(4)]
                first = [B*point % 1 for point in y]
                check(all(a == u+r*v and 0 < a < F(1, 2)
                          for r, a in enumerate(first)), "no carries")
                last = (2*B*y[3]) % 1
                check(last == 2*first[3], "adjacent chart doubling")
                joint = sum(weights[r]*A*y[r]*first[r] for r in range(3))
                joint += (A/2)*y[3]*last
                check(joint == 0 and y[1]-y[2] == -t, "joint chain phase")
        check(m*m*(1 << J)//(m*m) == m and F(m, 1 << J) == 1, "chain ends")
    # Endpoint factors must telescope for every possible path length.
    for vertices in range(1, 10):
        signs = [F(j*j-3*j, 7+j) for j in range(vertices+1)]
        total = -signs[0]+sum(signs[i]-signs[i+1] for i in range(vertices))+signs[-1]
        check(total == 0, "edge conversion telescoping")


def test_skew_returns():
    rng = Random(2718)
    C = ((F(1, 3), F(-2, 5)), (F(3, 10), F(-1, 2)))
    S = tuple(tuple((C[i][j]+C[j][i])/2 for j in range(2)) for i in range(2))
    K = tuple(tuple(C[i][j]-S[i][j] for j in range(2)) for i in range(2))

    def bil(x, A, y):
        return dot(x, matrix_vec(A, y))

    def scale(a, x):
        return tuple(a*v for v in x)

    def project(x):
        return scale(F(x[0]+2*x[1], 5), (1, 2))

    for _ in range(120):
        x = tuple(F(rng.randrange(-500, 500), 13) for _ in range(2))
        n = tuple(rng.randrange(-15, 16) for _ in range(2))
        u = sub(x, n)
        f, r = project(x), sub(x, project(x))
        nr = sub(n, project(n))
        rhs = ((bil(x, S, x)+bil(u, S, u)-bil(n, S, n))/2
               +bil(f, K, r)-bil(f, K, nr)+bil(r, K, u))
        check(bil(x, C, u) == rhs, "isotropic projection identity")
        delta = project((rng.randrange(-30, 40), rng.randrange(-30, 40)))
        f2 = add_all((f, delta), 2)
        check(bil(f2, K, sub(x, f2))-bil(f, K, r) == bil(delta, K, r),
              "change of fast projection")
        h, k = F(1, 37), F(-5, 23)
        m, m2 = [(30*rng.randrange(-9, 9), 30*rng.randrange(-9, 9)) for _ in range(2)]
        a, b = sub(scale(h, x), m), sub(scale(k, x), m2)
        lam = F(7, 9)+bil(x, S, x)/2
        L, L2 = 2*lam*h+2*bil(x, K, a), 2*lam*k+2*bil(x, K, b)
        check(2*bil(m, K, m2) == -h*L2+k*L+2*bil(a, K, b), "alternating returns")
        check(L == 2*F(7, 9)*h+bil(x, C, a)+bil(m, C, x), "slope")
        m = scale(30*rng.randrange(-12, 12), (1, 2))
        a = sub(scale(h, x), m)
        check(lam*h+bil(x, K, a) == (lam+bil(f, K, r))*h+bil(r, K, project(a)),
              "bounded corrected curvature")
    d = (-1, 3, -3, 1)
    for a, b in product(range(4), repeat=2):
        if a == b:
            continue
        i, j = (l for l in range(4) if l not in (a, b))
        t = lambda l: d[l]*F((b-l)*(l-a), (b-a)**2)
        check(t(i) != 0 and t(i) == -t(j), "two-source spectator slopes")


def test_delay_and_masks():
    # Exact gap injection with ties and an inaccessible component.
    for penalties in ((0, 0, 1), (3, 0, 100), (2, 1, 0)):
        out = set()
        for delays in product(range(5), repeat=3):
            scores = [x-y for x, y in zip(delays, penalties)]
            winner = max(range(3), key=scores.__getitem__)
            image = tuple(v+5*(i == winner) for i, v in enumerate(delays))
            after = [x-y for x, y in zip(image, penalties)]
            check(after[winner] >= 5+max(v for i, v in enumerate(after) if i != winner),
                  "score gap")
            check(image not in out and sum(image)-sum(delays) == 5, "delay injection")
            out.add(image)

    def context(i, j):
        if i == j:
            return 0, i
        level = ((i-1) ^ (j-1)).bit_length()
        return level, (((i-1) >> level) << level)+(1 << (level-1))

    contexts = [(i, j, *context(i, j)) for j in range(1, 42) for i in range(1, j+1)]
    for i, j, l, prefix in contexts:
        check(i <= prefix <= j, "winning prefix")
        for ii, jj, ll, later in contexts:
            if j <= jj and l == ll:
                check(i <= later and (i != ii or prefix == later), "overlap across branches")

    # Distances on a line with additional edges at three times.
    inf = 10**9
    xs = (0, 1, 2, 35, 36, 90, 91, 92)
    graphs = []
    for limit in (1, 3, 44, 60):
        D = [[0 if i == j else 1 if abs(x-y) <= limit else inf
              for j, y in enumerate(xs)] for i, x in enumerate(xs)]
        for k in range(len(xs)):
            for i, j in product(range(len(xs)), repeat=2):
                D[i][j] = min(D[i][j], D[i][k]+D[k][j])
        graphs.append(D)
    # A historical mask must continue even after it no longer wins.
    centers = (0, 5)
    masks = {}
    tested = set()
    for z in centers:
        rival = centers[1] if z == centers[0] else centers[0]
        profiles = [[max(-30, min(-20, -D[rival][i])) for D in graphs]
                    for i in range(len(xs))]
        def metric(i, j):
            return max(abs(a-b) for a, b in zip(profiles[i], profiles[j]))
        for t, D in enumerate(graphs):
            for pad in range(1, 5):
                mask = {i for i in range(len(xs)) if D[z][i] <= 10+pad and metric(z, i) <= pad}
                masks[z, t, pad] = mask
                check(not t or masks[z, t-1, pad] <= mask, "historical monotonicity")
                if pad > 1:
                    prev = masks[z, t, pad-1]
                    check(prev <= mask, "nested pads")
                    if D[z][rival] >= 50:
                        check(all(j in mask for i in prev for j in range(len(xs)) if D[i][j] <= 1),
                              "one-neighbor closure")
                        tested.add("closure")
    for t, u in combinations(range(len(graphs)), 2):
        D = graphs[u]
        if D[0][5] >= 50:
            check(all(D[i][j] > 1 for i in masks[0, t, 3] for j in masks[5, u, 4]),
                  "historical separation at finer time")
            tested.add("separation")
    check(len(tested) == 2, "mask examples exercised")


def test_band_transfer():
    rng = Random(640)
    for P in range(1, 13):
        band = range(1, P+2)
        coeff = {(p, q): rng.randrange(-6, 8) for p, q in product(band, repeat=2)}
        avg = lambda a: F(sum(a <= t for t in range(1, P+1)), P)
        left = sum((avg(q)-avg(p))*c for (p, q), c in coeff.items())
        right = sum(F(p-q, P)*c for (p, q), c in coeff.items())
        check(left == right, "exact transfer including terminal bands")
        for p, q in coeff:
            if p > q+2:
                check(q <= P and q <= p-1, "helper residual contains outgoing primal")
            if q > p+2:
                check(p <= P and p+1 <= q-1, "neighbor mask inside outgoing residual")
    # Exact sign selection of one position in each input with a common band.
    C = ((3, 5, 7), (-1, 0, 3))
    D = (1, -7)
    B = (2, 3, -1)
    for i, j in product(range(2), repeat=2):
        total = 0
        for bits in product((-1, 1), repeat=7):
            a, b, z = bits[:2], bits[2:4], bits[4:]
            total += a[i]*b[j]*dot(a, matrix_vec(C, z))*dot(b, D)*dot(z, B)
        check(F(total, 128) == dot(C[i], B)*D[j], "matched signs")


def test_height_arithmetic():
    # Model the lattice quotient by an integer functional with primitive kernel.
    rng = Random(765)
    for r, gap in ((8, 2), (12, 3)):
        for d in range(1, 2**(r-gap)):
            a = rng.randrange(1, 30)
            # quotient map (x,y) -> x - a*y
            c = 6**r
            multiplier = d//gcd(d, c)
            cls = F(c*multiplier, d)
            check(cls.denominator == 1 and int(cls) % 6**gap == 0, "power divisibility")
            t = rng.randrange(-10**8, 10**8)
            large = (int(cls)+a*t, t)
            lift = (int(cls)//6**gap+a*t, t)
            check(dot((1, -a), sub(large, tuple(6**gap*x for x in lift))) == 0,
                  "saturated lift")
            small = sub(lift, (a*t, t))
            check(small == (int(cls)//6**gap, 0), "short representative")
    for K in (2, 8, 32):
        for start in range(-10, 12):
            u, v, t = start-4*K, start-2*K, start+K
            check(u < v and v < t and t <= start+3*K-2*K,
                  "current refines later fine at block gap")
    # Test the density charge using two independent monotone directions.
    for n in (4, 8, 30):
        heights, gap = 22, 3
        P = [[i*(heights+3)+l for l in range(heights)] for i in range(n)]
        C = [[x+2 for x in row] for row in P]
        cost = sum(C[i][l]-P[i][l-gap] for i in range(n) for l in range(gap, heights))
        check(all(P[i][l] <= C[i][l] <= P[i+1][l]
                  for i in range(n-1) for l in range(heights)), "two-axis ranks")
        check(cost <= (n*gap+heights)*C[-1][-1], "bad height telescoping")
        for enum in range(1, heights):
            check(sum(F(1, j) for j in range(enum, heights+1))
                  <= sum(F(1, j) for j in range(1, heights+1)), "entry rank charge")


def test_output_windows():
    # Each triple is a perturbation of a large exact anchored relation.
    # The two nonfixed differences must be recovered even for determinant 3.
    dets = set()
    for i, fixed, j, k in permutations(range(4)):
        c, d = j-i, k-i
        dets.add(abs(d-c))
        for a, b in product(range(-3, 4), repeat=2):
            output, anchor = 6*a, 6*b
            x = F(d*output-anchor, d-c)
            y = F(anchor-c*output, d-c)
            check(x.denominator == y.denominator == 1, "integer after division")
            check(x+y == output and c*x+d*y == anchor, "window recovery")
    check(dets == {1, 2, 3}, "all window determinants")
    for i in range(4):
        roles = [j for j in range(4) if j != i]
        for j in roles:
            k, l = [q for q in roles if q != j]
            sets = []
            for v in range(-5, 6):
                gk, gl = 1000*(l-i)*v, -1000*(k-i)*v
                check((k-i)*gk+(l-i)*gl == 0, "anchored family")
                center = gk+gl
                win = {center+6*a*10**6+b for a in range(-2, 3) for b in range(-3, 4)}
                check(all(not win & S for S in sets), "disjoint fixed-vertex windows")
                sets.append(win)


def test_fourth_slot_flags():
    # A family in which all two-coordinate projections are injective.
    rng = Random(3141)
    counts = Counter()
    for prime in (5, 7, 11, 17):
        tuples = [tuple((j, (x+j*t) % prime) for j in range(4))
                  for x, t in product(range(prime), repeat=2)]
        for a, b in combinations(range(4), 2):
            check(len({(q[a], q[b]) for q in tuples}) == len(tuples), "global pair uniqueness")
        rng.shuffle(tuples)
        times = [tuples[s:s+prime-1] for s in range(0, len(tuples), prime-1)]
        unions = [set() for _ in times]
        survives = [set(batch) for batch in times]
        for omit in range(4):
            vertices = set((j, x) for j in range(4) if j != omit for x in range(prime))
            seen, earlier, losses = [], set(), 0
            for s, batch in enumerate(times):
                proj = [tuple(t[j] for j in range(4) if j != omit) for t in batch]
                seen += proj
                now = core(seen, vertices, 2)
                flags = now-earlier
                unions[s].update(flags)
                w = max(Counter(v for e in proj for v in e).values())
                hit = 0
                for t, e in zip(batch, proj):
                    if not set(e) <= now:
                        losses += 1
                        survives[s].discard(t)
                    elif set(e) <= earlier:
                        counts["previous"] += 1
                        survives[s].discard(t)
                    else:
                        check(set(e) & flags, "one new vertex in triple")
                        hit += 1
                check(hit <= w*len(flags), "side weight charge")
                earlier = now
            check(losses <= 2*len(vertices), "lost triple budget")
        for s, kept in enumerate(survives):
            counts["two new"] += len(kept)
            check(all(len(set(t) & unions[s]) >= 2 for t in kept), "all anchors force two")
            check(len(kept) <= len(unions[s])**2, "two-flag count")
        check(sum(map(len, unions)) <= 12*prime, "total flag cost")
    check(counts["previous"] and counts["two new"], "flag sample nonempty")
    for n in product((1, 2, 4, 8), repeat=4):
        a, b, c, d = sorted(n)
        check(F((a*b)**2, a*b*c*d) <= F(a, d), "unbalanced counts")


def test_block_comparison():
    d = (-1, 3, -3, 1)
    for x, y in product(range(-17, 18), repeat=2):
        # Solve m0+m1+m2+m3=0 and m1+2m2+3m3=0.
        t = (x+2*y, -2*x-3*y, x, y)
        check(sum(t) == dot(t, range(4)) == 0, "frequency constraints")
        check(sum(F(m*m, c) for m, c in zip(t, d)) == 0, "unitary progression")
    collisions = defaultdict(set)
    for x, y in product(range(-12, 13), repeat=2):
        collisions[x+y, x*x+y*y].add((x, y))
    check(max(map(len, collisions.values())) == 2, "fourth moment diagonal")
    K = 8
    position_masks = defaultdict(lambda: defaultdict(lambda: [set(), set()]))
    for depths in product(range(K), repeat=4):
        a, b = sorted(range(4), key=lambda j: depths[j])[:2]
        x, y = depths[a], depths[b]
        if x == y:
            fixed = tuple(j for j in range(4) if depths[j] == y)
            key, pos = (0, fixed), y
        else:
            height = (x ^ y).bit_length()
            width = 1 << height
            pos = (x//width)*width
            split = pos+width//2
            upper = tuple(j for j in range(4) if split <= depths[j] < pos+width)
            b = min(upper)
            check(pos <= x < split <= y < pos+width, "binary cut")
            check(all(j == a or j in upper or depths[j] >= pos+width for j in range(4)),
                  "leaf rectangle")
            key = (height, a, upper)
        position_masks[key][pos][0].add(depths[a])
        position_masks[key][pos][1].add(depths[b])
    for masks in position_masks.values():
        for u, v in combinations(masks.values(), 2):
            check(not u[0] & v[0] and not u[1] & v[1], "designated disjointness")
    for j in (2, 3):
        check(abs(1-j)+j+1 < 20, "burst rounding")


def test_final_order():
    for ck, cw in product((1, 5, 100, 10000), repeat=2):
        Q = 2+F(1, 100*ck)
        alpha = F(1, 500*cw)
        sigma = min(F(1, 400), alpha/8)
        check(2 < Q < 3 and 11*ck*(Q-2) < F(1, 8), "block exponent")
        check(2*cw*alpha < F(1, 200), "polynomial losses")
        p = 2+2*(Q-2)
        u = 2*p/(p-2)
        check(min(4, u, p) > Q and 2/u+2/p == 1, "mixed exponents")
        check(1-2/p == (Q-2)/(Q-1), "clipping power")
        gains = (1-20*F(1, 50), F(1, 100), 1-2*F(1, 10), F(1, 10), 1)
        check(min(gains)-2*cw*alpha > sigma and alpha/4 > sigma > 0,
              "positive final exponent")
    check(4**4*2*F(1, 10**12) < 1 and F(3, 20) < 1, "sampling and restart")


def test_search_and_transfer_order():
    # Try different deterministic guard choices and all basic U placements.
    for L in (1, 2, 3, 5, 6, 11, 16, 33, 65):
        for side in (-1, 0, 1, 2, 3):
            for direction in (1, -1):
                roles = sorted(range(4), reverse=direction < 0)
                initial = next(r for r in roles if r != side)
                states = [(1, L, initial, None, ((),)*4)]
                reached = []
                while states:
                    lo, hi, upper, lower, hist = states.pop()
                    check(upper != lower, "distinct guards")
                    if hi == L:
                        check(upper == initial and not hist[upper], "basic upper guard")
                    else:
                        check(hist[upper][-1] == L-hi+1, "upper guard rank")
                    if lo == 1:
                        check(lower is None, "initial lower state")
                    else:
                        check(hist[lower][-1] == -(L-lo+2), "lower residual rank")
                    other = next(r for r in roles if r not in (lower, upper))
                    if lo < hi:
                        mid = (lo+hi)//2
                        def insert(sign):
                            return tuple(row+((sign*(L-mid+1),) if j == other else ())
                                         for j, row in enumerate(hist))
                        states += [(lo, mid, other, lower, insert(1)),
                                   (mid+1, hi, upper, other, insert(-1))]
                        continue
                    reached.append(lo)
                    all_ranks = [abs(x) for row in hist for x in row]
                    check(len(set(all_ranks)) == len(all_ranks), "no repeated midpoint")
                    order = [other]+[r for r in roles if r != other]
                    full = [row+(L+1+order.index(j),) for j, row in enumerate(hist)]
                    for c, d in combinations(range(4), 2):
                        if side in (c, d):
                            continue
                        for choices in product((0, 1), repeat=sum(v < 0 for j in (c, d)
                                                               for v in full[j])):
                            it = iter(choices)
                            pair = [[abs(v) for v in full[j] if v > 0 or next(it)] for j in (c, d)]
                            while any(pair):
                                a, b = (row[-1] if row else 0 for row in pair)
                                high = int(b > a)
                                check(pair[high].pop() > (a if high else b),
                                      "other source strictly lower after expansion")
                check(sorted(reached) == list(range(1, L+1)), "one leaf per color")


def test_selector_factorization():
    # A role accepts all but a few heights. Expand the first-failure masks
    # on each finite trial sequence before taking expectations.
    accept = [
        [{0, 1, 2}, {1, 2, 3}, {0, 2, 3}],
        [{0, 1, 3}, {0, 2, 3}],
        [{0, 1, 2, 3}, {0, 2, 3}],
        [{0, 1, 3}, {0, 1, 2}]
    ]
    for width in (3, 4):
        for names in product(*(range(len(a)) for a in accept[:width])):
            masks = [accept[j][n] for j, n in enumerate(names)]
            simultaneous = set.intersection(*masks)
            for h in range(4):
                fails = [int(h not in masks[j] and all(h in p for p in masks[:j]))
                         for j in range(width)]
                check(sum(fails)+int(h in simultaneous) == 1, "failure assigned exactly once")
            tail = F(4-len(simultaneous), 4)
            value = sum(tail**n*(1-tail) for n in range(7))
            check(value+tail**7 == 1, "truncated selector identity")
    # Sample a summable first-failure assignment cost.
    for r in (3, 4):
        check(r**r*2*F(1, 10**12) < 1, "summable assignment cost")


def test_endpoint_parameters():
    for inputs, r in [((2, 3, 3), F(6, 7)), ((2, 4, 4), F(1)),
                      ((2, 8, 8), F(4, 3)), ((6, 6, 6), F(2)),
                      ((2, 6, None), F(3, 2)), ((4, 4, None), F(2))]:
        check(sum(F(1, p) for p in inputs if p) == 1/r, "reciprocal sum")
    for d in (2, 64, 1234):
        a = 2*d+3
        beta = (F(1, a**11)+F(1, d*a**10))/2
        theta = F(1, 4*a**7)
        check(d*a**10*beta < 1 < a**11*beta, "precision change")
        check(0 < theta*a**7 < 1, "pair error precedes projected bound")
    for n in range(2, 5):
        check(sum(comb(n, j)*(-1)**(n-j) for j in range(2, n+1))
              == (-1)**n*(n-1), "signed first fits")
    check(F(4, 3)*16**2*F(1, 1024) < F(1, 2), "absorption for every Q above two")


def rudin_shapiro(n):
    p = q = (1,)
    while len(p) < n:
        p, q = p+q, p+tuple(-v for v in q)
    check(len(p) == n and set(p) <= {-1, 1}, "sign polynomial")
    return p


def test_capped_resonances():
    # The Fourier transform of the centered interval is evaluated by sinc.
    # Complete each pair exactly before evaluating its complex coefficient.
    for k in (2, 4, 8):
        m = k*k
        density = F(1, 256*k**3)
        delta = float(density)
        signs, long_signs = rudin_shapiro(k), rudin_shapiro(16*m)

        def d_hat(n):
            check(-8*m <= n < 8*m, "last frequency in support")
            return (int(n == 0)+long_signs[8*m+n]/sqrt(32*m))/2

        base = abs(d_hat(0))*delta/4
        signed, capped = [base], [base]
        energy = F(1, 4)
        seen_b, seen_c, seen_pairs = {0}, {0}, {(0, 0)}
        for s in range(1, k+1):
            shift = 16*m*s
            coeffs = {
                2*k*l+h: signs[l]*(k-abs(h))*cexp(-2j*pi*h*s/k)/(2*k*k*sqrt(2*k))
                for l in range(k) for h in range(1-k, k)
            }
            check(len(coeffs) == k*(2*k-1), "no carrier collisions")
            check(abs(fsum(map(abs, coeffs.values()))-sqrt(k/2)/2) < 1e-13,
                  "band coefficient mass")
            # Both translated polynomials have this squared norm by Parseval.
            band_energy = F(sum((k-abs(h))**2 for h in range(1-k, k)), 8*k**4)
            check(abs(fsum(abs(z)**2 for z in coeffs.values())-float(band_energy))
                  < 1e-13, "translated band energy")
            energy += band_energy
            b = {3*(2*shift+i) for i in coeffs}
            c = {3*(-shift+i) for i in coeffs}
            check(seen_b.isdisjoint(b) and seen_c.isdisjoint(c), "separate bands")
            seen_b.update(b)
            seen_c.update(c)
            terms = []
            for i, vi in coeffs.items():
                for j, vj in coeffs.items():
                    p, q = -(3*shift+2*i+j), -(i+2*j)
                    x, y = 3*(2*shift+i), 3*(-shift+j)
                    check(p+x+y+q == x+2*y+3*q == 0, "both resonance equations")
                    check((p, q) not in seen_pairs, "unique resonance completion")
                    seen_pairs.add((p, q))
                    check(abs(p) <= 54*k**3 and abs(q) < 6*m, "frequency range")
                    a_hat = sin(pi*p*delta)/(pi*p) if p else delta
                    check(a_hat >= delta/2, "interval coefficient")
                    terms.append(a_hat*vi*vj*d_hat(q))
            u = fsum(map(abs, terms))
            check(u >= delta/(32*sqrt(32)), "absolute band lower bound")
            capped.append(min(delta, u))
            signed.append(abs(complex(fsum(t.real for t in terms),
                                      fsum(t.imag for t in terms))))
            check(signed[-1] <= delta*float(band_energy)*(1+1e-12),
                  "signed estimate on each diagonal band")
        check(energy <= 1, "total energy per family")
        check(delta/16 <= fsum(signed) <= delta, "signed density bounds")
        check(k*delta/(32*sqrt(32)) <= fsum(capped[1:]),
              "modulus lower bound excluding the constant band")
        check(fsum(capped) <= delta**(2/3), "capped modulus upper bound")
        check((k*density)**3 == density**2/256, "two-thirds scaling")


def grid(size, depth):
    width = size >> depth
    return [range(lo, lo + width) for lo in range(0, size, width)]


def one_column(depth, source, chart, weight):
    """Project (source,0) on a private-weight column on each dyadic cell."""
    scalar = [F(0)] * len(source)
    private = scalar.copy()
    for cell in grid(len(source), depth):
        num = sum(source[i] * chart[i] for i in cell)
        den = sum(chart[i] ** 2 + weight ** 2 for i in cell)
        coefficient = num / den
        for i in cell:
            scalar[i] = chart[i] * coefficient
            private[i] = weight * coefficient
    return tuple(scalar), tuple(private)


def average_at(depth, x):
    out = []
    for cell in grid(len(x), depth):
        value = sum(x[i] for i in cell) / len(cell)
        out.extend([value] * len(cell))
    return tuple(out)


def projection_checks():
    """Test frozen-source telescoping, normal equations and overlapping jumps."""
    levels = 4
    n = 1 << levels
    values = tuple(F((7 * i + 4) % 17 - 8, 9) for i in range(n))
    inner = tuple(F((3 * i + 2) % 5 - 2, 2) for i in range(n))
    psi = tuple(F((i * i + 3 * i) % 11 - 5, 5) for i in range(n))
    weight = F(1, 3)
    sources = [one_column(s, values, inner, F(1, 2))[0] for s in range(levels + 1)]
    assert len(set(sources)) == levels + 1

    # Use both the delayed difference and its individual increments.
    def outer(h, f):
        return one_column(h, f, psi, weight)

    def vector(h, f):
        physical, private = outer(h, f)
        return physical + private

    increments = [sub(vector(h + 1, values), vector(h, values))
                  for h in range(levels)]
    assert all(dot(x, y) == 0 for x, y in combinations(increments, 2))
    for delay in range(1, levels + 1):
        jumps = [sub(vector(s + delay, values), vector(s, values))
                 for s in range(levels + 1 - delay)]
        assert sum(dot(z, z) for z in jumps) <= delay * dot(values, values)

    count = 0
    wrong_freeze_detected = False
    for s, source in enumerate(sources[:-1]):
        residual = {}
        means = {}
        for h in range(s, levels + 1):
            physical, private = outer(h, source)
            residual[h] = tuple(a * (b - c) for a, b, c in zip(psi, source, physical))
            means[h] = average_at(h, residual[h])
            assert means[h] == tuple(weight * x for x in private)
        for cell in grid(n, s):
            zeta = tuple(F(2 * i - cell.start - cell.stop + 1, n)
                         if i in cell else F(0) for i in range(n))
            assert sum(zeta) == 0 and dot(means[s], zeta) == 0
            for start in range(s, levels + 1):
                lhs = dot(residual[start], zeta)
                rhs = dot(sub(means[start], means[s]), zeta)
                for h in range(start, levels):
                    e0 = average_at(h, zeta)
                    e1 = average_at(h + 1, zeta)
                    rhs += dot(sub(residual[h], residual[h + 1]),
                                   sub(zeta, e0))
                    rhs += dot(sub(means[h + 1], means[h]), sub(e1, e0))
                assert lhs == rhs
                other = sources[start]
                other_fit = outer(start, other)[0]
                wrong = tuple(a * (b - c) for a, b, c in zip(psi, other, other_fit))
                wrong_freeze_detected |= dot(wrong, zeta) != lhs
                count += 1
    assert wrong_freeze_detected
    return count


def expansion_checks():
    """Check (3.8), including absent predecessors and the final residuals."""
    inputs = (3, -5, 7, 4)
    count = 0
    for order in permutations(range(4)):
        last = [0] * 4
        history = [tuple(last)]
        fit = {0: 0}
        tags = {}
        for t in range(1, 18):
            j = order[(t - 1) % 4]
            tags[t] = j
            fit[t] = (11 * t + j) % 19 - 9
            last[j] = t
            history.append(tuple(last))
        for final in (4, 5, 8, 11, 12, 17):
            total = 0
            for t in range(2, final + 1):
                j = tags[t]
                for u in range(1, t):
                    i = tags[u]
                    if i == j:
                        continue
                    val = ((fit[u] - fit[max(0, u - 4)]) *
                           (fit[t] - fit[max(0, t - 4)]))
                    free = set(range(4)) - {i, j}
                    for k in free:
                        val *= inputs[k] - fit[history[t - 1][k]]
                    total += val
                    if t >= 5:
                        assert t - 4 >= 1
                        assert all(history[t - 1][k] >= max(1, t - 4) for k in free)
                        if u >= t - 4:
                            assert u >= t - 3
                            assert min(u - 4 if u > 4 else u, t - 4) >= max(1, t - 7)
            fitted = [fit[v] for v in history[final]]
            residual = sub(inputs, fitted)
            total += multiply(residual)
            for j in range(4):
                total += fitted[j] * multiply(residual[i] for i in range(4) if i != j)
            assert total == multiply(inputs)
            count += 1
    for n in range(2, 5):
        assert sum(comb(n, j) * (-1) ** (n - j) for j in range(2, n + 1)) == (
            (-1) ** n * (n - 1))
    return count


def multiply(values):
    result = 1
    for v in values:
        result *= v
    return result


def coordinate_checks():
    """All orderings, including the rare-pair and the nonsymmetric chart identities."""
    d = (-1, 3, -3, 1)
    assert all(sum(d[j] * j ** k for j in range(4)) == 0 for k in range(3))
    count = 0
    for i, j, o, l in permutations(range(4)):
        def coords(slot, first, second):
            return F(second - slot, second - first), F(slot - first, second - first)
        a1, b1 = coords(i, o, l)
        c1, d1 = coords(j, o, l)
        a, b = coords(o, i, j)
        assert 0 not in (a1, b1, c1, d1, a, b, a1 * d1 - b1 * c1)
        assert (a * a1 + b * c1, a * b1 + b * d1) == (1, 0)
        assert d[i] * a1 * b1 + d[j] * c1 * d1 == 0
        h, delta = i - o, l - o
        # Entrywise test of the matrix identity of Appendix P for a single matrix entry.
        for u, z, x, w, p, q in product((0, 1), repeat=6):
            v = u + delta * z
            y = x + delta * w + q
            lhs = (u + h * z) * (x + h * w + p)
            rhs = (a1 * u * x + b1 * v * y + h * (h - delta) * z * w
                   + (u + h * z) * p - b1 * v * q)
            assert lhs == rhs
        count += 1
    return count


def box_checks():
    """Prime-grid versions of the trace identity and the row extraction."""
    p = 7
    g = range(p)

    def four(support, u, v):
        return sum((x + u) % p in support and (x + v) % p in support and
                   (x + u + v) % p in support for x in support)

    pairs = [({0, 1}, {3}), ({2, 4, 6}, {0, 4, 5}), ({1, 2, 3, 4}, {0, 2, 3, 6}),
             ({0, 1, 4, 6}, {2, 3, 5, 6}), (set(g), {3, 5, 6})]
    count = 0
    for i, j, o, l in permutations(range(4)):
        def coord(r, s, t):
            return (t - r) * pow(t - s, -1, p) % p
        a1, b1 = coord(i, o, l), coord(i, l, o)
        c1, d1 = coord(j, o, l), coord(j, l, o)
        a, b = coord(o, i, j), coord(o, j, i)
        for e, f in pairs:
            rows = [{v for v in g if (a1 * u + b1 * v) % p in e and
                     (c1 * u + d1 * v) % p in f} for u in g]
            assert sum(map(len, rows)) == len(e) * len(f)
            trace = sum(len(r & t) ** 2 for r, t in product(rows, repeat=2))
            direct = sum(four(e, a1 * s, b1 * t) * four(f, c1 * s, d1 * t)
                         for s, t in product(g, repeat=2))
            diff = Counter((x - y) % p for x, y in product(e, repeat=2))
            energy = sum(n ** 2 for n in diff.values())
            assert trace == direct <= len(f) * energy
            assert energy == sum(four(e, s, t) for s, t in product(g, repeat=2))
            for u, row in enumerate(rows):
                q = {(c1 * u + d1 * v) % p for v in row}
                assert q <= f and len(q) == len(row)
                forced = {(a * x + b * z) % p for x in e for z in q}
                assert forced <= {(u + a * z) % p for z in diff}
            count += 1
    return count


def supports():
    for mask in range(1, 256):
        yield {x for x in range(8) if mask >> x & 1}


def difference_set_checks():
    """Finite path counting in the small-difference argument, then packing."""
    count = 0
    for e in supports():
        n = len(e)
        reps = Counter(x - y for x, y in product(e, repeat=2))
        rho = F(sum(v * v for v in reps.values()), n ** 3)
        gamma = rho / 2
        popular = {s for s, num in reps.items() if num >= gamma * n}
        adj = {x: {y for y in e if x - y in popular} for x in e}
        assert sum(map(len, adj.values())) >= gamma * n * n
        cutoff = gamma * gamma * n / 32
        bad = {x: {y for y in e if len(adj[x] & adj[y]) < cutoff} for x in e}

        def merit(subset):
            return len(subset) ** 2 - 16 * sum(len(bad[x] & subset) for x in subset)

        high = max(adj.values(), key=merit)
        assert merit(high) >= gamma ** 2 * n ** 2 / 2
        good = {x for x in high if 4 * len(bad[x] & high) <= len(high)}
        assert 4 * len(good) >= 3 * len(high) > 0
        diff = {x - y for x, y in product(good, repeat=2)}
        twice = Counter(x + y for x, y in product(popular, repeat=2))
        for z in diff:
            paths = sum(mult * twice[z - s] for s, mult in twice.items())
            assert paths >= F(len(high), 2) * cutoff ** 2
        expanded = {x + y for x in good for y in diff}
        assert len(expanded) * len(good) ** 3 <= len(diff) ** 4
        for width in (1, 2, 4, 8):
            inside = max(({z for z in diff if t <= z < t + width}
                          for t in diff), key=len)
            centers = []
            for x in sorted(good):
                if all(abs(x - y) >= 2 * width for y in centers):
                    centers.append(x)
            copies = {x + z for x in centers for z in inside}
            assert copies <= expanded and len(copies) == len(centers) * len(inside)
            for length in (1, 2, 4, 8):
                if length <= width:
                    for x in good:
                        lo = x // length * length
                        assert all(any(abs(y - t) <= 3 * width for t in centers)
                                   for y in range(lo, lo + length))
        count += 1
    return count


def deletion_checks():
    """Prefix locality, nested branch products, and the moments in (6.2)."""
    n = 16
    cells = [cell for s in range(5) for cell in grid(n, s)]
    events = {cell: int((cell.start * 3 + len(cell)) % 5 <= 2) for cell in cells}
    removed = {}
    sequence = [set() for _ in range(5)]
    for cell in cells:
        if events[cell]:
            ancestors = [j for j in removed if j.start <= cell.start and cell.stop <= j.stop]
            gone = set().union(*(removed[j] for j in ancestors))
            fresh = set(cell) - gone
            piece = set(sorted(fresh)[:1])
            removed[cell] = piece
            sequence[len(ancestors)].update(piece)
    assert sum(map(len, sequence)) == len(set().union(*sequence))
    for cell in cells:
        path = [j for j in removed if j.start <= cell.start and cell.stop <= j.stop]
        prefix = set().union(*sequence[:len(path)])
        assert set(cell) & prefix == set(cell) & set().union(*(removed[j] for j in path))
    bound = max(F(sum(events[j] * len(j) for j in cells
                      if j.start >= w.start and j.stop <= w.stop), len(w)) for w in cells)
    for w in cells:
        total = [sum(events[j] for j in cells if x in j and
                     j.start >= w.start and j.stop <= w.stop) for x in w]
        for k in range(1, 7):
            assert sum(u ** k for u in total) <= factorial(k) * bound ** k * len(w)

    # At each new piece P, split the second input only within P's subtree.
    # Different P may remove the very same point in the second input.
    counts = 0
    for cell in cells:
        path = [j for j in cells if j.start <= cell.start and cell.stop <= j.stop]
        p_pieces = [(j, removed[j]) for j in path if j in removed]
        used = set().union(*(p for _, p in p_pieces))
        kept = {x for x in cell if (x + len(path)) % 3}
        second = {x for x in cell if (x * len(path) + 2) % 5}
        true_pairs = Counter(product(kept, second))
        branches = Counter(product(kept - used, second))
        for j, piece in p_pieces:
            source = kept & piece
            rest = second.copy()
            for qroot in path[path.index(j):]:
                q = {x for x in rest if (x + len(qroot) + j.start) % 3 == 0}
                branches.update(product(source, q))
                rest.difference_update(q)
            branches.update(product(source, rest))
        assert true_pairs == branches
        counts += 1
    return counts


def parameter_checks():
    """Exact inequalities in (6.5), illustrative recursion and example tuples."""
    cases = 0
    for kappa in (F(1), F(1, 2), F(1, 10**6)):
        m = kappa / 1000
        theta = m / 2
        q = 1 / (F(1, 2) - theta)
        assert 2 < q < 3
        for p in (2, 3):
            loss = p * (m + theta)
            exponent = kappa / 12 - 9 * m
            assert kappa / (4 * q) - loss - 2 * m >= exponent > 0
            assert kappa / 2 - loss - 3 * m >= exponent
            # These sample exponents are for the recursion alone.
            # They do not estimate the exponent of the analytic theorem.
            for cost in (1, 20, 10**6):
                cap = m / (2 * cost)

                def gain(edges, old):
                    if not edges:
                        return min(kappa, old) / 10**4
                    second = cap / 2
                    after = gain(edges - 1, min(old, second))
                    first = min(cap / 2, after / (4 * cost))
                    assert cost * first < after / 2
                    return min(exponent, after / 2, gain(edges - 1, min(old, first)))

                assert gain(comb(p, 2), F(1)) > 0
                cases += 1
    for eta in (F(1, 100), F(1, 10**9)):
        u = F(1, 2) + 2 * eta
        for third in (F(0), F(1, 4), F(1, 2)):
            alpha = (F(1, 2), F(1, 2), third)
            assert max(alpha) < u and sum(alpha) <= 3 * u
            assert 1 / sum(alpha) >= F(2, 3)
        s = F(1, 2) + eta / 2 + F(1, 6)
        assert 0 < 1 - s < u and 1 < 1 / s < 2
    return cases


def test_thresholds():
    """Check the range and rank-summation arithmetic with sample gains."""
    half = F(1, 2)
    for eta in (F(1, 1000), F(1, 10**9)):
        u = half + 2*eta

        def admissible(alpha):
            return min(alpha) >= 0 and max(alpha) < half+eta and sum(alpha) > half-eta

        # The example with one input below two, the strong endpoints and an
        # output strictly above two. An input reciprocal of zero means infinity.
        examples = [
            (half+eta/2, F(1, 12), F(1, 12)),
            (half, half, F(0)), (half, half, half),
            (half, half, F(1, 4)), (half, F(0), F(0)),
            (F(1, 6),)*3, ((half-eta/2)/3,)*3,
        ]
        assert 1 < 1/sum(examples[0]) < 2
        assert 1/sum(examples[1]) == 1
        assert 1/sum(examples[2]) == F(2, 3)
        assert 1/sum(examples[-1]) > 2
        for vector in examples:
            for alpha in set(permutations(vector)):
                assert admissible(alpha)
                s = sum(alpha)
                active = [x for x in (max(1-s, 0), *alpha) if x > 0]
                slack = min(u-max(active), (3*u-sum(active))/len(active))
                assert slack > 0 and 1/s > half
                powers = [x + slack/2 for x in active]
                assert max(powers) < u and sum(powers) < 3*u
                if s <= 1:
                    assert sum(active) == 1 < sum(powers)
                else:
                    assert sum(x/s for x in active) == 1
                    # In units of log 2, reserve half the available decay.
                    decay = slack/10
                    loss = s + decay*len(active)
                    epsilon = decay/(4*loss)
                    assert loss*epsilon < decay/2
        target = (F(2, 3), F(1, 12), F(1, 12))
        assert 1/sum(target) == F(6, 5) and not admissible(target)
        assert not admissible((half+eta, F(0), F(0)))
        assert not admissible((half-eta, F(0), F(0)))


def main():
    if not __debug__:
        raise SystemExit("Run without optimization so assertions are enabled.")
    tests = (projection_checks, expansion_checks, coordinate_checks, box_checks,
             difference_set_checks, deletion_checks, parameter_checks, test_thresholds,
             test_binary, tree_projection, test_graphs, phases_and_forms,
             check_peeling, completed_volume, symmetric_and_skew, test_scale_parameters,
             chart_identities, shifted_graphs, period_counts, conversion_checks, chain_checks,
             test_skew_returns, test_delay_and_masks, test_band_transfer,
             test_height_arithmetic, test_output_windows, test_fourth_slot_flags,
             test_block_comparison, test_search_and_transfer_order,
             test_selector_factorization, test_final_order,
             test_endpoint_parameters, test_capped_resonances)
    for test in tests:
        count = test()
        suffix = "" if count is None else f" ({count} cases)"
        print(f"PASS {test.__name__}{suffix}")
    print(f"Passed {len(tests)} finite test groups.")


if __name__ == "__main__":
    main()
