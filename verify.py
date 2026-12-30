#!/usr/bin/env python3
"""Exact finite checks for the companion manuscript (main.tex). Standard library only.

Formal polynomial equalities and arithmetic in Q, Q(sqrt(2)) and finite
groups are exact. Finite model checks have the ranges given below. They
do not assert an operator norm inequality on all trees.
"""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement, permutations, product
from math import factorial, gcd
from random import Random
from pathlib import Path
import re

if not __debug__:
    raise RuntimeError("run without -O")
rng = Random(344)
checks = []


def test(fn):
    checks.append(fn)
    return fn


def dot(a, b):
    assert len(a) == len(b)
    return sum(x*y for x, y in zip(a, b))


def transpose(a):
    return list(zip(*a))


def mv(a, x):
    return [dot(r, x) for r in a]


def mm(a, b):
    return [mv(transpose(b), x) for x in a]


def add(x, y):
    assert len(x) == len(y)
    return [u+v for u, v in zip(x, y)]


def sub(x, y):
    assert len(x) == len(y)
    return [u-v for u, v in zip(x, y)]


def mul(t, x):
    return [t*u for u in x]


def bilin(x, a, y):
    return dot(x, mv(a, y))


def eye(n):
    return [[Q(i == j) for j in range(n)] for i in range(n)]


def reduce_rows(a, width=None):
    a = [list(map(Q, row)) for row in a]
    pivots = []
    if not a:
        return a, pivots
    for j in range(len(a[0]) if width is None else width):
        i = len(pivots)
        k = next((k for k in range(i, len(a)) if a[k][j]), None)
        if k is None:
            continue
        a[i], a[k] = a[k], a[i]
        a[i] = mul(1/a[i][j], a[i])
        for l in range(len(a)):
            if l != i and a[l][j]:
                a[l] = sub(a[l], mul(a[l][j], a[i]))
        pivots.append(j)
    return a, pivots


def inv(a):
    n = len(a)
    rows, piv = reduce_rows([list(x)+y for x, y in zip(a, eye(n))], n)
    assert len(piv) == n
    return [r[n:] for r in rows]


def det(a):
    if not a:
        return 1
    return sum((-1)**i * x * det([list(r[:i])+list(r[i+1:]) for r in a[1:]])
               for i, x in enumerate(a[0]))


class Poly:
    """Sparse polynomials over Q, with monomials represented by sorted tuples."""
    def __init__(self, t=0):
        if isinstance(t, dict):
            self.c = {k: v for k, v in t.items() if v}
        elif isinstance(t, str):
            self.c = {(t,): Q(1)}
        else:
            self.c = {(): Q(t)} if t else {}

    @staticmethod
    def coerce(t):
        return t if isinstance(t, Poly) else Poly(t)

    def __eq__(self, t):
        return self.c == self.coerce(t).c

    def __add__(self, t):
        z = Counter(self.c)
        z.update(self.coerce(t).c)
        return Poly(z)

    __radd__ = __add__

    def __neg__(self):
        return Poly({k: -v for k, v in self.c.items()})

    def __sub__(self, t):
        return self + (-self.coerce(t))

    def __rsub__(self, t):
        return -self + t

    def __mul__(self, t):
        z = Counter()
        for a, x in self.c.items():
            for b, y in self.coerce(t).c.items():
                z[tuple(sorted(a+b))] += x*y
        return Poly(z)

    __rmul__ = __mul__

    def deriv(self, name):
        ans = Counter()
        for m,v in self.c.items():
            if name in m:
                n = list(m)
                n.remove(name)
                ans[tuple(n)] += v*m.count(name)
        return Poly(ans)

    def substitute(self, name, val):
        ans = Poly()
        for m,v in self.c.items():
            ans += v*prod(val if t == name else Poly(t) for t in m)
        return ans

    def __truediv__(self, k):
        return self*Q(1, k)


def symbols(s):
    return list(map(Poly, s.split()))


def vector(s, n=2):
    return [Poly(s+str(i)) for i in range(n)]


class Quad:
    """a+b sqrt(2), with rational a,b."""
    def __init__(self, a, b=0):
        self.a, self.b = Q(a), Q(b)

    @staticmethod
    def cast(t):
        return t if isinstance(t, Quad) else Quad(t)

    def __add__(self, x):
        x = self.cast(x)
        return Quad(self.a+x.a, self.b+x.b)

    __radd__ = __add__

    def __neg__(self):
        return Quad(-self.a, -self.b)

    def __sub__(self, x):
        return self+(-self.cast(x))

    def __rsub__(self, x):
        return -self+x

    def __mul__(self, x):
        x = self.cast(x)
        return Quad(self.a*x.a+2*self.b*x.b, self.a*x.b+self.b*x.a)

    __rmul__ = __mul__

    def __truediv__(self, x):
        x = self.cast(x)
        n = x.a*x.a-2*x.b*x.b
        return self*Quad(x.a/n, -x.b/n)

    def __rtruediv__(self, t):
        return self.cast(t)/self

    def __eq__(self, x):
        x = self.cast(x)
        return self.a == x.a and self.b == x.b


SLOPES = [(Q(0), Q(-5, 2), Q(1, 3), Q(7)),
          (Quad(0), Quad(1), Quad(0, 1), Quad(1, -2)),
          (Quad(0), Quad(2, 3), Quad(-5, 1), Quad(7, -4))]
slots = range(4)


@test
def coordinates_and_frequency_elimination():
    # Formal change to free coordinates, including subtraction of output tests.
    x, t, a, b, h, j = symbols('x t a b h j')
    assert (b-a)*(x+j*t) == (b-j)*(x+a*t)+(j-a)*(x+b*t)
    assert (j-a)*(x+h*t)-(h-a)*(x+j*t) == (j-h)*(x+a*t)
    slopes, freq = vector('c', 4), vector('f', 4)
    for i, l in permutations(slots, 2):
        d = lambda p: dot([c-slopes[p] for c in slopes], freq)
        assert d(i)-(slopes[l]-slopes[i])*sum(freq) == d(l)
    for c in SLOPES:
        w = []
        for i in slots:
            den = 1
            for l in slots:
                if i != l:
                    den *= c[i]-c[l]
            w.append(1/den)
        assert sum(w) == dot(w, c) == dot(w, [z*z for z in c]) == 0
        assert dot(w, [z*z*z for z in c]) == 1
        for i, j, a, b in permutations(slots):
            row = lambda l: [(c[b]-c[l])/(c[b]-c[a]), (c[l]-c[a])/(c[b]-c[a])]
            m = [row(i), row(j)]
            assert det(m) == (c[j]-c[i])/(c[b]-c[a])
            assert all(t != 0 for r in m for t in r)
            y = [Q(5, 7)-Q(8, 3)*z for z in c]
            assert mv(m, [y[a], y[b]]) == [y[i], y[j]]
            assert dot([m[1][1]/det(m), -m[0][1]/det(m)], [y[i], y[j]]) == y[a]
            # Null vectors of the two frequency constraints.
            f = [w[l]*(3-2*c[l]) for l in slots]
            assert sum(f) == dot(f, c) == 0
            assert (c[b]-c[a])*f[a] == sum((c[l]-c[b])*f[l] for l in (i, j))


@test
def return_and_strip_polynomials():
    # R1, the increment with its integral phase restored, R2 and R3.
    x, m, r, n = [vector(v) for v in ('x','m','r','n')]
    C = [vector('c0'), vector('c1')]
    S = [mul(Q(1, 2), add(u, v)) for u, v in zip(C, transpose(C))]
    K = [mul(Q(1, 2), sub(u, v)) for u, v in zip(C, transpose(C))]
    w = sub(x, m)
    assert 2*bilin(x,C,w) == (bilin(x,S,x)+bilin(w,S,w)-bilin(m,S,m)
                               + 2*bilin(x,K,w))
    delta = add(n, r)
    assert bilin(add(x,delta),C,add(w,r))-bilin(x,C,w) == (
        bilin(x,C,r)+bilin(n,C,x)-bilin(n,C,m)+bilin(r,C,w)+bilin(delta,C,r))
    assert bilin(x,C,r)+bilin(n,C,x) == bilin(x,S,delta)+2*bilin(x,K,r)-bilin(x,K,delta)
    # When x and delta come from a common chart block, the last term vanishes.
    X, Y, sig = [vector(v) for v in ('X','Y','sig')]
    h, k, q = symbols('h k q')
    rh, sk = sub(mul(h,X), r), sub(mul(k,Y), sig)
    lhs = 2*bilin(rh,K,sk)
    rhs = k*(h*q+2*bilin(Y,K,r))-h*(k*q+2*bilin(X,K,sig))+2*bilin(r,K,sig)
    assert lhs-rhs == 2*h*k*bilin(X,K,Y)
    # R4 with projected components; R6 with the fast-fast pairing explicit.
    F, G, R, T = [vector(s) for s in ('F','G','R','T')]
    residue = sub(mul(h,add(F,R)),n)
    assert bilin(add(G,T),K,residue)-h*bilin(G,K,R)-bilin(T,K,residue) == (
        h*bilin(G,K,F)-bilin(G,K,n))
    # R4 for two variables: both off-diagonal terms enter the correction.
    v,w = symbols('v w')
    correction = bilin(add(mul(v,F),mul(w,G)),K,add(mul(v,R),mul(w,T)))
    assert correction.deriv('v').deriv('w')==bilin(F,K,T)+bilin(G,K,R)
    assert bilin(add(F,R),K,sub(add(F,R),add(G,T))) == (
        bilin(F,K,R)-bilin(F,K,T)+bilin(R,K,sub(add(F,R),add(G,T)))-bilin(F,K,G))
    # P7, independently in the two possible orientations (no symmetry of K needed).
    y, z = symbols('y z')
    U, V, carry = [vector(s) for s in ('U','V','s')]
    for y0, z0 in ((y,z),(z,y)):
        Vp = sub(add(V,mul(z0-y0,T)),carry)
        assert y0*bilin(F,C,Vp)+z0*bilin(T,C,U) == (
            y0*bilin(F,C,V)+y0*bilin(T,C,U)+y0*(z0-y0)*bilin(F,C,T)
            -y0*bilin(F,C,carry)+(z0-y0)*bilin(T,C,U))
    assert 2*y*z == y*y+z*z-(z-y)*(z-y)
    # Averaging the two mixed derivative bounds in P6.
    assert (q+2*bilin(G,K,R)+q+2*bilin(F,K,T))/2 == q+bilin(G,K,R)+bilin(F,K,T)


@test
def complete_strip_split_and_frame():
    # Verify both lift carries, the three pairs in P7, and all the z-only terms
    # appearing in P6 with nontrivial fast/slow projections.
    K = [[0,2,3,0],[-2,0,1,5],[-3,-1,0,4],[0,-5,-4,0]]
    E = lambda x: [x[0],0,0,0]
    L = lambda x: [0,0,0,x[3]]
    P, N = lambda x: sub(x,E(x)), lambda x: sub(x,L(x))
    B = lambda a,b: bilin(a,K,b)
    for rep in range(40):
        A = [Q(rng.randrange(-100,100),7) for _ in slots]
        T = [Q(rng.randrange(-100,100),11) for _ in slots]
        y,z = Q(rep-22,5), Q(3*rep-59,16)
        def lift(a,t):
            j = [int(x*t//1) for x in a]
            return sub(mul(t,a),j), j
        (U,m),(V,n0),(Up,m0),(Vp,n) = [lift(a,t) for t in (y,z) for a in (A,T)]
        F, G, R, S = E(A), L(T), P(A), N(T)
        c,d = N(sub(n,n0)),P(sub(m,m0))
        assert c == sub(mul(z-y,S),N(sub(Vp,V)))
        assert d == sub(mul(y-z,R),P(sub(U,Up)))
        assert B(F,G) == B(F,L(Vp)) == B(G,E(U)) == 0
        pure_y = y*(B(A,U)+B(F,N(V))+B(S,E(U))+B(R,N(V))+B(S,P(U)))
        pure_z = z*(B(T,Vp)+B(G,P(Up))+B(R,L(Vp)))
        mix = (B(F,S)+B(R,S))*y*(z-y)+B(G,R)*z*(y-z)
        rem = -y*B(add(F,R),c)-z*B(G,d)+(z-y)*B(S,U)+(y-z)*B(R,L(Vp))
        assert B(add(mul(y,A),mul(z,T)),add(U,Vp)) == pure_y+pure_z+mix+rem
    # P22-P24. Sign phases, rational Pythagorean frames; unitary Walsh modes.
    H = [[1,1,1,1],[1,-1,1,-1],[1,1,-1,-1],[1,-1,-1,1]]
    frames = [[Q(3,5),Q(4,5)],[Q(5,13),Q(-12,13)]]
    b = [[(-1)**(z+e)*a for e,a in enumerate(frames[z%2])] for z in slots]
    assert all(dot(v,v) == 1 for v in b)
    for g in product((-1,0,1),repeat=4):
        c = [[sum(g[z]*b[z][e]*h[z] for z in slots)/4 for e in range(2)] for h in H]
        assert sum(dot(v,v) for v in c) == Q(dot(g,g),4)
        for z in slots:
            assert sum(H[j][z]*dot(b[z],c[j]) for j in slots) == g[z]
    nu,B,u,v = symbols('nu B u v')
    assert nu*v == B*v+(nu-B)*u+(nu-B)*(v-u)


@test
def cyclic_translation_and_symmetry():
    # U_{h,x} U_{k,y} = e(-yh/p) U_{h+k,x+y}. A matrix is
    # represented by one nonzero phase per row and the column shift.
    for p in (3,5,7):
        Z = range(p)
        half = (p+1)//2
        for h, x, k, y in product(Z,repeat=4):
            for z in Z:
                assert (-x*z-y*(z+h)+y*h+(x+y)*z) % p == 0
                assert ((-x*h+x*z)-x*(z-h)) % p == 0
                # The two-step commutator for arbitrary labels.
                assert ((-x*z-y*(z+h))-(-y*z-x*(z+k))-(x*k-y*h))%p==0
        for h,x in product(Z,repeat=2):
            phases = Counter((-x*z)%p for z in Z if (z+h)%p == z)
            if not h and not x:
                assert phases == Counter({0:p})
            else:
                assert len({phases[n] for n in Z}) == 1
        for x,y,fx,fy in product(Z,repeat=4):
            a = fx*y-fy*x
            assert (half*a-((half*fx)%p*y-fy*((half*x)%p))) % p == 0
            assert (-fy*x-half*((fy-fx)*(y-x)-fy*y-fx*x+a)) % p == 0
            # D33 exponent when there is no cube wrap.
            assert (half*((fx+fy)*(x+y)-fx*x)-fy*x-half*fy*y-half*a) % p == 0
        for x,y,fx,fy,fs in product(Z,repeat=5):
            fz = fs+fx+fy
            assert (-fs*(x-y)-(-fz*x+fx*x+fz*y-fy*y-(fx*y-fy*x))) % p == 0
        # Exact trace expansion: coefficient vector of p-th roots.
        gam = [(h,(h*h+h+1)%p) for h in Z]
        # T^*T before any division, grouping equal labels with the cocycle.
        gram = defaultdict(Counter)
        for (h,x),(k,y) in product(gam,repeat=2):
            gram[((k-h)%p,(y-x)%p)][((y-x)*h)%p] += 1
        tr = Counter()
        for ph in gram.values():
            for a,b in product(ph,repeat=2):
                tr[(a-b)%p] += p*ph[a]*ph[b]
        # Independent matrix multiplication of T^*T in coefficient arithmetic.
        gram2 = defaultdict(Counter)
        for z,(h,x),(k,y) in product(Z,gam,gam):
            gram2[((z+h)%p,(z+k)%p)][((x-y)*z)%p] += 1
        tr2 = Counter()
        for ph in gram2.values():
            for a,b in product(ph,repeat=2):
                tr2[(a-b)%p] += ph[a]*ph[b]
        assert len({tr2[j]-tr[j] for j in Z}) == 1
        assert sum(tr.values()) == p*sum(sum(ph.values())**2 for ph in gram.values())
    # Formal D15, D21, D22 and D34 differences without field enumeration.
    x,y,s,mx,my,ms,d,md,a = symbols('x y s mx my ms d md a')
    assert -ms*(x-y) == (-(mx+my+ms)*x+mx*x+(mx+my+ms)*y-my*y-(mx*y-my*x))
    assert -(md+my-mx)*(a+x) == (-md*a-md*x+mx*a+mx*x/2-my*a-my*y/2
                                 +(my-mx)*(y-x)/2+(mx*y-my*x)/2)
    # D35 Parseval in the shift. Off-diagonal terms vanish by orthogonality.
    for p in (3,5,7):
        Z = range(p)
        for l in Z:
            pairs = [(n,m) for n,m in product(Z,repeat=2) if (n-m)%p == l]
            for (n,m),(a,b) in product(pairs,repeat=2):
                if n == a:
                    assert m == b
                else:
                    assert sorted((n-a)*s%p for s in Z) == list(Z)


@test
def lattice_lift_and_gauge():
    # Exact residue identities D24, D27, D30.
    x,t,lam,beta = symbols('x t L b')
    T,G,W = vector('T'),vector('G'),vector('W')
    H = sub(W,mul(t,T))
    assert (lam*(x-t)*(x-t)+beta*(x-t)+(x-t)*dot(G,H) ==
            lam*x*x+beta*x+x*(dot(G,W)+(-2*lam-dot(G,T))*t)
            +lam*t*t-beta*t-t*dot(G,H))
    N = vector('N')
    J = [[Poly('J'),Poly('K')],[Poly('K'),Poly('I')]]
    z = sub(mul(x,T),N)
    assert bilin(z,J,z)-2*x*bilin(T,J,z)+x*x*bilin(T,J,T) == bilin(N,J,N)
    j, d, e = vector('j'),vector('d'),vector('e')
    Z = sub(mul(x,T),N)
    assert dot(add(mul(x,G),add(j,d)), add(Z,e)) == (
        x*dot(G,Z)+dot(d,Z)+x*dot(j,T)-dot(j,N)+dot(add(mul(x,G),add(j,d)),e))
    # Actual lattice with a linear map on it and a nontrivial integral part.
    for p in (5,7,11):
        theta = [Q(1,p), Q(3,p)]
        basis = [[Q(1,p),0],[Q(3,p),1]]
        D = inv(basis)
        form = [[Q((p+1)//2*2,p),Q((p+1)//2*3,2*p)],
                [Q((p+1)//2*3,2*p),0]]
        sym = mm(transpose(D),mm(form,D))
        for x in range(-2*p,2*p):
            n = [int((x*y+Q(1,2))//1) for y in theta]
            z = sub(mul(x,theta),n)
            k,l = mv(D,z)
            assert k%p == x%p and l.denominator == 1
            assert (bilin(z,sym,z)-Q((p+1)//2,p)*(2*k+3*l)*x)%1 == 0
            J = [[int(y//1) for y in row] for row in sym]
            t = mul(2,mv(J,theta))
            j = [int(y//1) for y in t]
            gamma = sub(t,j)
            lam = (-bilin(theta,J,theta)+dot(j,theta))%1
            assert (bilin(z,J,z)-x*dot(gamma,z)-lam*x*x)%1 == 0
    # D11 smoothing: exact coefficient table for a product of cos^(2N),
    # symmetrized on the finite cyclic grid.
    for p in (7,13):
        for S in ((1,),(1,3),(1,3,4)):
            poly = Counter({0:1})
            for c in S:
                for _ in range(4):
                    z = Counter()
                    for n,u in poly.items():
                        for k,w in ((-1,1),(0,2),(1,1)):
                            z[(n+k*c)%p] += u*w
                    poly = z
            assert sum(poly.values()) == 4**(4*len(S))
            assert all(poly[x] == poly[-x%p] for x in range(p))
            assert set(poly) == {dot(S,t)%p for t in product(range(-4,5),repeat=len(S))}


def sumsets(A,B,p):
    return {tuple((a+b)%p for a,b in zip(x,y)) for x in A for y in B}


def minus(A,p):
    return {tuple(-v%p for v in x) for x in A}


def subsets(A):
    A = list(A)
    for n in range(len(A)+1):
        yield from map(set,combinations(A,n))


@test
def finite_addition_and_graphs():
    # All sets of Z/5 and Z/7; minimization, translated growth, difference
    # bounds, and reconstruction of each four-step path from its differences.
    for p in (5,7):
        S = [(j,) for j in range(p)]
        sets = list(subsets(S))
        for A in sets[1:]:
            neg = minus(A,p)
            K = Q(len(sumsets(A,neg,p)),len(A))
            k,Y = min(((Q(len(sumsets(Y,neg,p)),len(Y)),Y) for Y in subsets(A) if Y),
                      key=lambda v: v[0])
            assert k <= K
            for C in sets:
                Z = sumsets(Y,C,p)
                assert len(sumsets(Z,neg,p)) <= k*len(Z)
            double = sumsets(A,A,p)
            assert len(sumsets(double,minus(double,p),p)) <= K**4*len(A)
            ne = Counter((x[0]-y[0])%p for x,y in product(A,repeat=2))
            assert sum(ne.values()) == len(A)**2
            assert sum(t*t for t in ne.values()) <= len(A)**3
        for x,y,z,u,w in product(range(p),repeat=5):
            a,b,c,d = (x-y)%p,(z-y)%p,(z-u)%p,(w-u)%p
            assert (a-b+c-d)%p == (x-w)%p
            assert ((x-a)%p,(x-a+b)%p,(x-a+b-c)%p) == (y,z,u)
        # All small graphs on four shifts. Check vertical multiplicity and lifts.
        for ff in product(range(p),repeat=4):
            A = set(enumerate(ff))
            D = sumsets(A,minus(A,p),p)
            D2 = sumsets(D,D,p)
            D4 = sumsets(D2,D2,p)
            D6 = sumsets(D4,D2,p)
            V = {g for g in D6 if g[0]==0}
            assert len(sumsets(V,A,p)) == len(V)*len(A)
            assert len(V) <= Q(len(D),len(A))**14
            if len(V) == 1:
                phi = dict(D2)
                assert len(phi) == len(D2)
                for s,t in product(phi,repeat=2):
                    u = (s+t)%p
                    if u in phi:
                        assert phi[u] == (phi[s]+phi[t])%p
        # Spectral dissociation: constant coefficient of all nontrivial products.
        for A in subsets(range(1,p)):
            if len(A)>3:
                continue
            nz = [dot(sorted(A),u)%p for u in product((-1,0,1),repeat=len(A)) if any(u)]
            if 0 not in nz:
                assert len(nz)+1 == 3**len(A)
                assert all(nz.count(x) == nz.count(-x%p) for x in range(p))
    # Whole graph covering, including repeated successful rounds before stopping.
    p = 101
    A = {(x,7*x%p) for x in range(p)}
    D = {(0,0)}
    original = set(D)
    choices = []
    while True:
        pack,union = [],set()
        for z in sorted(A):
            V = sumsets({z},D,p)
            if V.isdisjoint(union):
                pack.append(z)
                union.update(V)
            if len(pack)==4:
                break
        if len(pack)<4:
            assert A <= sumsets(set(pack),sumsets(D,minus(D,p),p),p)
            break
        choices.append(pack)
        D = union
        assert len(D)==4**len(choices)*len(original)
    assert len(choices)==3


def parts(n, depth):
    size = n//(2**depth)
    return [range(i,i+size) for i in range(0,n,size)]


def avg(a, I):
    return sum((a[i] for i in I), Q(0))/len(I)


def cond(a,h):
    return [avg(a,I) for I in parts(len(a),h) for i in I]


def fit(f, h, columns, weights):
    # Return physical projection and *all* augmented private coordinates.
    n = len(f)
    out = [[Q(0)]*n for _ in range(1+len(columns))]
    for I in parts(n,h):
        t = min(h+1,len(columns))
        a = [[avg([u*v for u,v in zip(x,y)],I)+(weights[j]**2 if i==j else 0)
              for j,y in enumerate(columns[:t])] for i,x in enumerate(columns[:t])]
        y = [avg([u*v for u,v in zip(x,f)],I) for x in columns[:t]]
        coef = mv(inv(a),y)
        assert mv(a,coef) == y
        for k in I:
            out[0][k] = dot(coef,[x[k] for x in columns[:t]])
            for j in range(t):
                out[j+1][k] = weights[j]*coef[j]
    return out


@test
def depth_dependent_projection():
    n = 16
    cols = [[Q(((i+2)*(j+3)+j*j)%13-6,6) for i in range(n)] for j in slots]
    weights = [Q(1,3),Q(1,5),Q(1),Q(1,2)]
    zeta = [Q((i*i+4*i)%17,17) for i in range(n)]
    f = [Q(i-8,8) for i in range(n)]
    # Source consists of an inner residual followed by permanent deletions.
    X = []
    for s in range(5):
        g = fit(f,s,cols[::-1],weights[::-1])[0]
        X.append([x if i>=s else 0 for i,x in enumerate(sub(f,g))])
    assert X[1]!=X[2]
    def data(s,h):
        P = fit(X[s],h,cols,weights)
        d = [a*b for a,b in zip(cols[0],sub(X[s],P[0]))]
        m = cond(d,h)
        assert m == mul(weights[0],P[1])
        return d,m,sum(P,[])
    D = {(s,h):data(s,h) for s in range(5) for h in range(s,5)}
    wrong = 0
    for s in range(5):
        proj = [D[s,h][2] for h in range(s,5)]
        increments = [proj[0]]+[sub(y,x) for x,y in zip(proj,proj[1:])]
        assert all(dot(x,y)==0 for x,y in combinations(increments,2))
        assert sum(dot(x,x) for x in increments) == dot(proj[-1],proj[-1])
        for H in range(s,5):
            for I in parts(n,s):
                z = [v if i in I else 0 for i,v in enumerate(zeta)]
                def tel(tab):
                    total = dot(tab[H][1],z)
                    for h in range(H,4):
                        d,m,_ = tab[h]
                        d1,m1,_ = tab[h+1]
                        total += dot(sub(d,d1),sub(z,cond(z,h)))
                        total += dot(sub(m1,m),sub(cond(z,h+1),cond(z,h)))
                    return total
                target = dot(D[s,H][0],z)
                assert target == tel({h:D[s,h] for h in range(H,5)})
                wrong += target != tel({h:D[h,h] for h in range(H,5)})
    assert wrong > 0
    # Binary prefix partition and orthogonal overlap multiplicity.
    for n in range(1,65):
        hits = Counter()
        for stop in range(n+1):
            start = 0
            for j in reversed(range(n.bit_length())):
                if stop & (1<<j):
                    assert start%(1<<j)==0
                    hits[j,start]+=1
                    start += 1<<j
            assert start==stop
        for K in range(n+1):
            cnt = Counter(j for s in range(n+1) for j in range(s+1,min(n,s+K)+1))
            assert max(cnt.values(),default=0)<=K


def prod(seq):
    ans = 1
    for x in seq:
        ans = ans*x
    return ans


@test
def cyclic_fit_expansion():
    # (3.8) polynomial identity for every prefix up to four full cycles.
    F = vector('X',4)
    g = {i:Poly('g'+str(i)) for i in range(1,17)}
    def pos(t):
        return (t-1)%4
    def previous(j,t):
        return g.get(t-(t-1-j)%4,Poly())
    def inc(t):
        return g[t]-g.get(t-4,0)
    total = Poly()
    for t in range(1,17):
        for u in range(1,t):
            if pos(u)==pos(t):
                continue
            rem = [j for j in slots if j not in (pos(u),pos(t))]
            total += inc(u)*inc(t)*prod(F[j]-previous(j,t-1) for j in rem)
            if t>=5:
                assert all(previous(j,t-1)!=0 for j in rem)
                if u>=t-4:
                    assert u>=t-3
                    assert all(l<=0 or l>=max(1,t-7) for l in [u,u-4,t,t-4])
                else:
                    assert max(u,u-4)<t-4
        f = [previous(j,t) for j in slots]
        r = sub(F,f)
        leftover = prod(r)+sum(f[j]*prod(r[k] for k in slots if k!=j) for j in slots)
        assert prod(F) == total+leftover
    for i,j in combinations(slots,2):
        assert (F[i]-g[i+1])*(F[j]-g[j+1]) == (
            F[i]*F[j]-F[i]*g[j+1]-g[i+1]*F[j]+g[i+1]*g[j+1])


@test
def fourth_moment_and_second_row():
    # Z/5 models, all nonempty support sets and all distinct nonzero slopes
    # relative to the two endpoint coordinates 0,1.
    p = 5
    Z = range(p)
    masks = list(subsets(Z))[1:]
    for A in masks:
        r = Counter((x-y)%p for x,y in product(A,repeat=2))
        energy = sum(v*v for v in r.values())
        assert energy == sum(all((x+d)%p in A for d in (0,s,t,s+t))
                             for x,s,t in product(Z,repeat=3))
        for a,c in permutations((2,3,4),2):
            b,d = 1-a,1-c
            det0 = (a*d-b*c)%p
            e,f = d*pow(det0,-1,p)%p,-b*pow(det0,-1,p)%p
            assert (e*a+f*c)%p==1 and (e*b+f*d)%p==0
            for B in masks:
                rows = [{v for v in Z if (a*u+b*v)%p in A and (c*u+d*v)%p in B}
                        for u in Z]
                hs = sum(len(X & Y)**2 for X,Y in product(rows,repeat=2))
                assert hs <= len(B)*energy
                assert sum(map(len,rows)) == len(A)*len(B)
                assert max(map(len,rows))<=min(len(A),len(B))
                u = max(Z,key=lambda u: len(rows[u]))
                Q0 = {(c*u+d*v)%p for v in rows[u]}
                assert len(Q0)==len(rows[u]) and Q0<=B
                assert {(e*x+f*y)%p for x in A for y in Q0} <= {(u+e*z)%p for z in r}
                if a==2 and c==3:
                    def four(H,j,k):
                        return sum((x+j)%p in H and (x+k)%p in H and
                                   (x+j+k)%p in H for x in H)
                    assert hs == sum(four(A,a*s,b*t)*four(B,c*s,d*t)
                                     for s,t in product(Z,repeat=2))
    # Separated translates used to pay for arbitrary descendant lengths.
    for A in subsets(range(7)):
        if not A:
            continue
        D = {x-y for x in A for y in A}
        for r in (1,2,3):
            for a in (-3,-1,2):
                U = {a*x for x in D}
                X = max(({v for v in U if l<=v<=l+r} for l in U), key=len)
                centers = []
                for x in sorted(A):
                    if all(abs(a*(x-y))>2*r for y in centers):
                        centers.append(x)
                spread = {a*x+z for x in centers for z in X}
                assert len(spread)==len(X)*len(centers)
                assert spread <= {a*(x+z) for x in A for z in D}
                assert all(min(abs(a*(x-y)) for y in centers)<=2*r for x in A)


@test
def decreasing_masks_and_splitting():
    # Original masks shrink independently of P and Q. Q may overlap across P.
    allx = set(range(5))
    P = [{0,2},{1,4}]
    lists = [[{1,2},{3}],[{0,2},{1,4}]]
    for E,F in product(subsets(allx),repeat=2):
        E0 = E-set.union(*P)
        terms = [set(product(E0,F))]
        for x,Y in zip(P,lists):
            terms.append(set(product(E&x,F-set.union(*Y))))
            terms.extend(set(product(E&x,F&y)) for y in Y)
        assert Counter(t for T in terms for t in T) == Counter(product(E,F))
    # Carleson moment inequality on all binary decision schedules of depth two.
    cells = [set(I) for h in range(3) for I in parts(4,h)]
    for count in product(range(3),repeat=7):
        M = max(Q(sum(len(I)*v for I,v in zip(cells,count) if I<=J),len(J)) for J in cells)
        for J in cells:
            N = [sum(v for I,v in zip(cells,count) if x in I and I<=J) for x in J]
            for k in (1,2,3,6):
                assert sum(x**k for x in N)<=factorial(k)*M**k*len(J)


def block_diag(mats):
    n = sum(len(m) for m in mats)
    ans = [[Q(0)]*n for _ in range(n)]
    pos = 0
    for a in mats:
        for j,r in enumerate(a):
            ans[pos+j][pos:pos+len(a)] = r
        pos += len(a)
    return ans


def matrix_sum(terms):
    ans = []
    for t in terms:
        ans = [add(x,y) for x,y in zip(ans,t)] if ans else t
    return ans


def project(columns):
    tr = transpose(columns)
    return mm(columns,mm(inv(mm(tr,columns)),tr))


@test
def rational_return_and_slot_changes():
    # R2: recover bounded bases from maximal minors, even at large speed.
    for m in (5,15,25):
        A = [[m,0],[0,5],[m,5],[2*m,-5]]
        minors = [abs(det([A[i],A[j]])) for i,j in combinations(slots,2)]
        g = 0
        for w in minors:
            g = gcd(g,w)
        assert g==m*5
        for i,j in combinations(slots,2):
            L = [A[i],A[j]]
            if not det(L):
                continue
            B = [mul(Q(det(L),g),row) for row in mm(A,inv(L))]
            assert all(y.denominator==1 and abs(y)<=max(minors)//g for r in B for y in r)
            assert project(A)==project(B)
        # Group order and 3^k bound by enumeration in this model.
        C = [(Q(a,m),Q(b,5)) for a in range(m) for b in range(5)]
        assert all(all(t.denominator==1 for t in mv(A,c)) for c in C)
        assert (2*m+1)*11<=9*len(C) and len(C)==g
    # A4.4: irrational quartet with two independent horizontal speeds.
    # An exact rational model of X,Y uses coordinates (v,sqrt(2)v,w,sqrt(2)w).
    def dil(u):
        return [[u.a,u.b],[2*u.b,u.a]]
    def rep(u):
        return block_diag([dil(u),dil(u)])
    def skew(u):
        B = mm([[2,0],[0,1]],dil(u))
        return [[0,0]+row for row in B]+[mul(-1,row)+[0,0] for row in B]
    for c in SLOPES[1:]:
        d = [1/prod(c[i]-c[j] for j in slots if j!=i) for i in slots]
        K = [skew(x) for x in d]
        assert all(det(k)!=0 for k in K)
        U = [list(row)+col for t in c for row,col in zip(eye(4),rep(t))]
        E = project(U)
        assert mm(E,E)==E and mm(E,U)==U
        assert not any(any(row) for row in mm(transpose(U),mm(block_diag(K),U)))
        # The joint image of the two columns satisfies all A4c rows.
        coords = [Quad(3),Quad(0,3),Quad(-7),Quad(0,-7)]
        X,Y = coords*4,[z*v for z in c for v in coords]
        assert mv(E,X)==X and mv(E,Y)==Y
        for i,j,h,m in permutations(slots):
            a,b = c[j]-c[i],c[h]-c[i]
            T = rep(a/b)
            assert mv(T,mul(b,coords))==mul(a,coords)
            assert mm(T,rep(b))==rep(a)
            # Tensor after eliminating i and m by two different left slopes.
            terms = [mm(transpose(rep(c[s]-c[i])),mm(K[s],rep(c[s]-c[m]))) for s in (j,h)]
            assert matrix_sum(terms)==[[0]*4 for _ in slots]
            assert det(terms[0])!=0
            # Apply A7b simultaneously to an entire integer correction, first
            # with anchor i and then after subtracting the output at anchor m.
            trans = {a0:{l:rep((c[l]-c[a0])/(c[h]-c[a0]))
                         for l in slots} for a0 in (i,m)}
            common = 1
            for dic in trans.values():
                for matrix in dic.values():
                    for row in matrix:
                        for v in row:
                            common = common*v.denominator//gcd(common,v.denominator)
            arr = [[common*(3*l+2*k-5) for k in slots] for l in slots]
            freq = [dot(r,coords) for r in arr]
            tim = dot([u-c[i] for u in c],freq)
            out = sum(freq)
            for anchor in (i,m):
                row = [sum(dot(arr[l],col) for l,col in
                           enumerate(cols)) for cols in
                       zip(*(transpose(trans[anchor][l]) for l in slots))]
                assert all(u.denominator==1 for u in row)
                assert tim-(c[anchor]-c[i])*out == (c[h]-c[anchor])*dot(row,coords)
    # A4.4 quotient by the radical and corrected quadratic; here rank 2 in 3.
    B = [[1,2,-1],[0,1,3]]
    J = [[0,5],[-5,0]]
    K = mm(transpose(B),mm(J,B))
    right = mm(transpose(B), inv(mm(B,transpose(B))))
    assert mm(B,right)==eye(2)
    assert mm(transpose(right),mm(K,right))==J
    a,b,r = vector('a',3),vector('b',3),vector('r',3)
    u = Poly('u')
    error = sub(mul(u,a),b)
    assert (bilin(a,K,r)*u*u+bilin(mv(B,b),J,mv(B,error))
            -bilin(b,K,add(error,mul(u,r))) == bilin(error,K,r)*u)
    assert bilin(a,K,b)==bilin(mv(B,a),J,mv(B,b))
    # Difference correction in A4.3 with the isotropic pairing left explicit.
    z = vector('z',3)
    assert (bilin(add(a,z),K,sub(r,z))-bilin(a,K,r) ==
            bilin(z,K,r)+bilin(z,K,a))


@test
def stabilization_and_lattice_divisibility():
    # Every pattern of strict growth up to dimension 9.
    for n in range(10):
        for k in range(n+1):
            for changes in combinations(range(1,2*n+4),k):
                assert any(l not in changes and l+1 not in changes for l in range(1,2*n+3))
    # A4c, concrete Laurent quotient with one invertible variable.
    # Relations are X_1=X_0, Y_1=d X_1=X_0 in this two-component test.
    for l in (0,1,2,3):
        dim = 2*(2*l+3)
        def row(j,a):
            v = [0]*dim
            v[2*(a+l+1)+j] = 1
            return v
        R = [f for a in range(-l,l+1) for f in
             (sub(row(1,a),row(0,a)),sub(row(1,a+1),row(0,a)))]
        reduced,piv = reduce_rows(R)
        def red(v):
            for j,r in zip(piv,reduced):
                v = sub(v,mul(v[j],r))
            return v
        assert red(row(0,0))==red(row(1,0))
        if l:
            for a in (-1,1):
                assert red(row(0,a))==red(row(1,a))==red(row(0,0))
    # A23 in the integral quotient by span{(2,3)}. The primitive
    # quotient map is (x,y) -> 3x-2y. Use nonprime bases as well.
    for q,d in product((2,3,4,6,10,12),range(1,65)):
        R,delta = 17,10
        for k in (-7,1,5):
            z = q**R*d*k//gcd(q**R,d)
            assert d*z % (q**R)==0
            assert z % (q**delta)==0
            x,y = z+2,z+3
            assert 3*x-2*y==z
            w = z//(q**delta)
            assert 3*(x-q**delta*w)-2*(y-q**delta*w)==0


@test
def color_prefix_masks_and_bands():
    # A5.1, injection for the delay gap, including ties.
    for scores in product((0,1,3),repeat=3):
        image = set()
        for raw in product(range(7),repeat=3):
            v = sub(raw,scores)
            i = v.index(max(v))
            new = list(raw)
            new[i]+=5
            val = sub(new,scores)
            assert val[i]>=5+max(x for j,x in enumerate(val) if i!=j)
            assert tuple(new) not in image
            image.add(tuple(new))
    def prefix(i,j):
        if i==j:
            return 0,i
        power = ((i-1)^(j-1)).bit_length()
        return power,(((i-1)>>power)<<power)+(1<<(power-1))
    for i in range(1,65):
        seq = [prefix(i,j) for j in range(i,65)]
        assert seq == sorted(seq)
        assert all(i<=w<=j for (_,w),j in zip(seq,range(i,65)))
    # Two successive clipping lower endpoints. Monotonicity and adjacency
    # after a certificate keep earlier portions equal at the high cutoff.
    seqs = list(combinations_with_replacement(range(7),4))
    def clip(x,t,u=5):
        return max(t,min(x,u))
    for a,b in product(seqs,repeat=2):
        norms = [max(abs(clip(x,t)-clip(y,t)) for x,y in zip(a,b)) for t in range(5)]
        assert norms==sorted(norms,reverse=True)
        for s in slots:
            if a[s]<=2 and all(abs(x-y)<=1 for x,y in zip(a[s:],b[s:])):
                assert norms[3]<=1
    for d0 in (2000,4000,10000):
        for P in (1,7,10**6):
            L = d0**32
            H = 100*P*(L+1)
            B2 = 100*(H+1)
            B1 = d0**10*B2*(H+1)
            R = 10*d0*(d0+1)*B2
            assert (10*R*H+2*R+10)*2*d0<B1
            assert 20*P*(L+1)+31*P+1<H
            assert 2*H+1<4*B2
    # A6.2 all split paths, distinct transfer ranks and singleton guards.
    for L in range(1,66):
        def visit(l,u,high,low,seen):
            if l==u:
                assert high==l or (high is None and l==L)
                assert low==l-1 or (low is None and l==1)
                assert len(seen)==len(set(seen))
                return [l]
            m = (l+u)//2
            w = seen+[L-m+1]
            return visit(l,m,m,low,w)+visit(m+1,u,high,m,w)
        assert visit(1,L,None,None,[])==list(range(1,L+1))
    # (A19) including both terminal bands, and all nonzero near offsets.
    for P in range(1,41):
        for p,q in product(range(1,P+2),repeat=2):
            assert sum(int(q<=j)-int(p<=j) for j in range(1,P+1))==p-q
            if p>q+2:
                assert q<=P and q<=p-1
            if q>p+2:
                assert p<=P and p+1<=q-1
    # Sign expectation selecting two independent positions and a shared band.
    for i,j,a,b,k,l in product(range(2),repeat=6):
        z = sum(e[i]*e[a]*e[2+j]*e[2+b]*e[4+k]*e[4+l]
                for e in product((-1,1),repeat=6))
        assert z==64*int(i==a and j==b and k==l)


def connected(n,edges):
    parent = list(range(n))
    def root(i):
        while i!=parent[i]:
            i = parent[i]
        return i
    for i,j in edges:
        parent[root(i)] = root(j)
    out = defaultdict(set)
    for j in range(n):
        out[root(j)].add(j)
    return list(out.values())


@test
def fine_coarse_graphs_and_energy_counts():
    # A21 same-block and later-block inclusions, with denominator growth.
    for q in (2,3,6):
        for modes in ((-20,-7,-2,0,4,19,40),(-31,-13,2,3,7,18,39)):
            def edges(block,l,coarse):
                R = Q(2)**(block+(3 if coarse else 0))
                return {(i,j) for i,j in combinations(range(len(modes)),2)
                        if any(abs(modes[i]-modes[j]+Q(n*19,q**l))<=R
                               for n in range(-q**l,q**l+1))}
            for l in (0,1):
                for b in (-3,-1,1,3):
                    f,c = edges(b,l,False),edges(b,l,True)
                    assert f<=c<=edges(b+3,l,False)
                    assert f<=edges(b,l+1,False) and c<=edges(b,l+1,True)
                    assert all(any(a<=d for d in connected(7,c)) for a in connected(7,f))
    # A7.4 rank telescopes and the marked fraction sum with increasing sets.
    for _ in range(100):
        n,m,D,delta = 9,35,29,4
        crops = [[0]*m for _ in range(2*n)]
        for i in range(2*n):
            for j in range(m):
                crops[i][j] = min(D,max(crops[i-1][j] if i else 0,
                                         crops[i][j-1] if j else 0)+rng.randrange(3))
        total = sum(crops[2*i+1][j]-crops[2*i][j-delta]
                    for i in range(n) for j in range(delta,m))
        assert total<=n*delta*D+m*D
        sizes = sorted(rng.randrange(1,D+1) for _ in range(m))
        marks = [set(rng.sample(range(m),3)) for _ in range(D)]
        cost = sum(Q(sum(i in marks[t] for t in range(a)),a) for i,a in enumerate(sizes))
        assert cost<=3*sum(Q(1,i+1) for i in range(D))
    # A7.4 and A8.1 intersection and propagation fractions.
    for n in range(1,1000):
        p0 = n*100//121+1
        p1 = n*10//11+1
        assert 10*(p0+p1-n)>n and 2*p1>n
    # A9.2 first-failure disjoint events and product estimate constants.
    for r in (3,4):
        for flags in product((0,1),repeat=r):
            assert prod(flags)+sum(prod(flags[:j])*(1-flags[j]) for j in range(r))==1
        assert 4**r*2*Q(1,10**12)<1
    assert (Q(8,10**12)**100)*(3**500)<1


def core(V,edges,d):
    V = set(V)
    while True:
        E = [e for e in edges if V.issuperset(e)]
        degrees = Counter(i for e in E for i in e)
        v = next((x for x in V if degrees[x]<d),None)
        if v is None:
            return V
        V.remove(v)


def graph_count(edges,d):
    # Edges in each list arrive simultaneously. Pair uniqueness and flag charging.
    V = set(v for column in edges for e in column for v in e)
    allpairs = [tuple(sorted(pair)) for column in edges for e in column for pair in combinations(e,2)]
    assert len(set(allpairs))==len(allpairs)
    previous,seen,peeled,flags = set(),[],[],[]
    for t,column in enumerate(edges):
        seen += column
        W = core(V,seen,d)
        assert previous<=W
        flag = W-previous
        flags.append(flag)
        for e in column:
            if not W.issuperset(e):
                peeled.append((t,e))
            elif not previous.issuperset(e):
                assert flag.intersection(e)
        previous = W
    assert len(peeled)<=d*len(V)
    assert sum(map(len,flags))==len(previous)
    entry = {v:t for t,F in enumerate(flags) for v in F}
    late = Counter(max(entry.get(v,len(edges)) for v in e) for t,e in peeled)
    for t,e in peeled:
        assert max(entry.get(v,len(edges)) for v in e)>t
    for t,F in enumerate(flags+[V-previous]):
        assert late[t]<=max(0,d-1)*len(F)
    return previous


@test
def peeling_seeds_and_time_volume():
    latin = [(i,3+j,6+(i+j)%3) for i,j in product(range(3),repeat=2)]
    for E in subsets(latin):
        for d in (1,2,3):
            graph_count([sorted(E)[:2],sorted(E)[2:5],sorted(E)[5:]],d)
    m = 23
    latin = [(i,m+j,2*m+(i+j)%m) for i,j in product(range(m),repeat=2)]
    rng.shuffle(latin)
    V = graph_count([latin[i:i+17] for i in range(0,len(latin),17)],16)
    assert len(V)==3*m
    # Greedy seed argument at minimum degree 23.
    seeds,links = set(),set()
    while True:
        parts0 = connected(3*m,links)
        small = [C for C in parts0 if 2*len(C)<m]
        if not small:
            break
        touches = Counter()
        for C in small:
            u = min(C)
            options = {x for e in latin if u in e and len(C.intersection(e))==1
                       for x in e if x!=u}
            assert len(options)*2>=m
            touches.update(options)
        v,ct = max(touches.items(),key=lambda x:x[1])
        assert v not in seeds and ct*6>=len(small)
        seeds.add(v)
        links.update(tuple(x for x in e if x!=v) for e in latin if v in e)
        nxt = connected(3*m,links)
        assert 2*sum(2*len(C)<m for C in nxt)<=2*len(small)-ct
    # Rank exchange, completing only with the first independent future rows.
    def rank(A):
        return len(reduce_rows(A)[1])
    rows = [[1,0,0],[10,0,0],[2,1,0],[1,15,0],[0,0,1],[1,1,20],[0,0,200]]
    weights = [1,1000,10**8]
    assert all(dot(y,weights)>6*dot(x,weights) for x,y in zip(rows,rows[1:]))
    def fill(A,B):
        C = list(A)
        for v in B:
            if rank(C+[v])>len(C):
                C.append(v)
        return C
    A = []
    for i,v in enumerate(rows):
        before = abs(det(fill(A,rows[i:])))
        if rank(A+[v])>len(A):
            A.append(v)
            assert abs(det(fill(A,rows[i+1:])))==before
        else:
            coeff = mv(inv(mm(A,transpose(A))),mv(A,v))
            j = max(range(len(A)),key=lambda j:abs(coeff[j]))
            assert abs(coeff[j])>2
            A[j] = v
            assert abs(det(fill(A,rows[i+1:])))==before*abs(coeff[j])
    # The fourth slot forces two distinct flags in the four-core case.
    for flags in subsets(slots):
        if all(flags.intersection(t) for t in combinations(slots,3)):
            assert len(flags)>=2


@test
def dyadic_occupancy_and_annuli():
    # A2: large subsets of an index interval force all short differences.
    for n in (4,8,12,16):
        for missing in range(n//4):
            for C in combinations(range(n),missing):
                A = set(range(n))-set(C)
                assert set(range(-n//4,n//4+1)) <= {x-y for x,y in product(A,repeat=2)}
    # P3: distance bins, grouping transitivity, exceptional lengths.
    for X in ((Q(1,103),Q(1,7)),(Q(3),Q(1,2**160),Q(2**94))):
        F,m = 3,len(X)
        g = {dot(v,X) for v in product(range(-F,F+1),repeat=m)}
        diff = {x-y for x,y in combinations(g,2)}
        def bin_index(q):
            h = abs(q.numerator).bit_length()-q.denominator.bit_length()
            return h if abs(q)>=Q(2)**h else h-1
        bins = {bin_index(d) for d in diff}
        assert len(bins)<=m*(2+(2*(m+1)*factorial(m)*(2*F)**m).bit_length())
        U = 256
        norms = {Q(2)**s for s in range(-200,210)
                 if not any(l-8<=-s<=l+9 for l in bins)}
        changes = set()
        for r in norms:
            groups = []
            for v in sorted(g):
                if not groups or (v-groups[-1][-1])*r*U>=1:
                    if groups:
                        assert (v-groups[-1][-1])*r>U
                    groups.append([v])
                else:
                    groups[-1].append(v)
            assert all((h[-1]-h[0])*r*U<1 for h in groups)
            changes.add(tuple(map(len,groups)))
        assert len(changes)<=2*len(bins)+1
    for r in range(1,201):
        assert sum(Q(1,2**j) for j in range(r)) < 2
        assert sum(Q(1,4**j) for j in range(r)) < Q(4,3)


@test
def local_and_global_exponents():
    # In (6.5) the two density powers agree. The limiting value at q=3
    # bounds them from below throughout 2 < q < 3.
    k = Poly('kappa')
    m = k/1000
    assert k/4-7*m == Q(243,1000)*k
    for p in (1,2,3):
        assert Q(1,4)-Q(p+4,1000)>0
        for kap in (Q(1), Q(1,20), Q(1,10**6)):
            loss = kap/1000
            theta = loss/2
            q = 1/(Q(1,2)-theta)
            tau_power = kap*q/(q+1)
            assert 2 < q < 3 and tau_power/q == kap-tau_power == kap/(q+1)
            assert tau_power/q-4*loss-p*theta > kap/4-7*loss
    # Basic finite convex hull test of the truncated cube via dependent rounding.
    for cap in (2,3):
        for v in product(range(5),repeat=4):
            if sum(v)>4*cap:
                continue
            frac = [j for j,x in enumerate(v) if 0<x<4]
            if not frac:
                assert sum(int(x>0) for x in v)<=cap
                continue
            a = frac[0]
            direction = [int(j==a) for j in slots]
            if len(frac)>1:
                direction[frac[1]] = -1
            else:
                assert sum(v)<4*cap
            for end in (sub(v,direction),add(v,direction)):
                assert all(0<=x<=4 for x in end) and sum(end)<=4*cap
            assert add(sub(v,direction),add(v,direction))==mul(2,v)
    # Formal log-distance identities in (8.2), (8.3) and their common slack.
    t,u,a,v = symbols('t u a v')
    assert a*t-a*u+v*(u-t)==-(v-a)*(t-u)
    assert a*t-a*u==-a*(u-t)
    for gain in (Q(1,50),Q(1,10000),Q(1,10**8)):
        eta = gain
        for p in ((Q(1,2),Q(1,2),0),(Q(1,2),)*3,(Q(1,2)+eta/2,)*3,
                  ((Q(1,2)-eta/2)/3,)*3,((Q(1,2)-eta*Q(999,1000))/3,)*3,
                  (Q(1,2)+eta*Q(999,1000),)*3,(Q(1,2),0,0),(Q(1,2)+eta/2,Q(1,12),Q(1,12))):
            s = sum(p)
            assert 1/s>Q(1,2) and s>Q(1,2)-eta and max(p)<Q(1,2)+eta
            alpha = list(p)+[max(0,1-s)]
            powers = [a+min(eta/8,(Q(1,2)+gain-a)/2) if a else 0 for a in alpha]
            assert max(powers)<=Q(1,2)+gain and sum(powers)<=3*(Q(1,2)+gain)
            if s>1:
                assert sum(a/s for a in p)==1
    # A9.4 and A12. Exponents of h after epsilon, rho and P are chosen.
    assert 1+3*6==19
    assert min(1-Q(20,50),Q(1,100),1-Q(2,10),Q(1,10),1)==Q(1,100)
    for cK,cW in product((1,2,7,3000),repeat=2):
        kap = Q(1,16*cK)
        alpha = Q(1,800*cW)
        assert Q(1,100)-2*cW*alpha>=Q(1,200)
        assert Q(1,2)-2*cK*kap>Q(1,8)
        assert alpha/16>0


@test
def kernel_cancellation_and_cutoffs():
    # Product of differential operators on a polynomial: restriction to
    # x=u-c_j t intertwines D_j with differentiation in t.
    X,T,U = symbols('X T U')
    slopes = vector('a',4)
    def D(f,c):
        return f.deriv('T')-c*f.deriv('X')
    polynomial = (T*T*T*T)/24+(X*T+X*X+T*T)*T*T*T
    W = polynomial
    plateau = (T*T*T*T)/24
    for c in slopes:
        W = D(W,c)
        plateau = D(plateau,c)
    assert plateau == 1
    for j in slots:
        y = U-slopes[j]*T
        g = polynomial
        for l in slots:
            if l!=j:
                g = D(g,slopes[l])
        assert W.substitute('X',y)==g.substitute('X',y).deriv('T')
        # Pairing with an exponential with frequency (xi,c_j xi) gives zero.
        assert prod((slopes[j]-a)*X for a in slopes)==0
    assert prod(T-a*0 for a in slopes)==T*T*T*T
    # Three shifted grids, including negative scales.
    for b in (Q(0),Q(1,3),Q(-1,3)):
        assert (2*b-(-b))%1==0
    for x in range(300):
        distances = [abs(Q(x,300)-a-round(Q(x,300)-a)) for a in (Q(0),Q(1,3),Q(-1,3))]
        assert max(distances)>=Q(1,3)
    # On smooth pieces use phi'''(t/a) as the primitive in a with sign -1/t.
    for t in (-11,-7,-3,-1,1,3,7,11):
        for A,B in combinations((2,4,6,8),2):
            q = lambda v: 6-4*v*v+7*v**4 if abs(v)<1 else 0
            F = lambda v: q(v)-q(0)*int(abs(v)<1)
            lhs = (q(Q(t,A))-q(Q(t,B)))/Q(t)
            assert lhs+Q(q(0),t)*int(A<abs(t)<B)==(F(Q(t,A))-F(Q(t,B)))/Q(t)
    # Test also symbolically on all three regions.
    a,b,d = symbols('atA atB at0')
    for A,B in ((1,1),(0,1),(0,0)):
        assert a-b+d*(B-A)==(a-d*A)-(b-d*B)


@test
def decreasing_restrictions_and_maximal_averages():
    # All lifetimes on four atoms, including empty initial masks and
    # simultaneous resets. The sets at two precisions need not be nested.
    cells = [frozenset(I) for h in range(3) for I in parts(4,h)]
    for life in product(range(4),repeat=4):
        true = [frozenset(x for x in I if life[x] > (i+1).bit_length()-1)
                for i,I in enumerate(cells)]
        def freeze(d):
            frozen, resets, deleted = [], [], set()
            for i,I in enumerate(cells):
                B = true[0] if i == 0 else frozen[(i-1)//2] & I
                if len(B-true[i]) > d*len(I):
                    assert deleted.isdisjoint(B-true[i])
                    deleted.update(B-true[i])
                    resets.append(I)
                    B = true[i]
                assert true[i] <= B <= I and len(B-true[i]) <= d*len(I)
                frozen.append(B)
            for J in cells:
                assert d*sum(len(I) for I in resets if I<=J) <= len(J)
            return frozen
        for d in (Q(1),Q(1,2),Q(1,4),Q(1,8)):
            B,C = freeze(d),freeze(d/2)
            for i,I in enumerate(cells):
                assert len(B[i]^C[i]) <= 2*d*len(I)
            def values(i):
                return [(int(x in B[i])-int(x in C[i]))*(-1)**x*(x+1) for x in range(4)]
            variation = sum(abs(values(i)[x]-values((i-1)//2)[x])
                            for i in range(1,7) for x in cells[i])
            assert variation <= 2*sum(range(1,5))
            for i in range(3):
                g = values(i)
                a = avg(g,cells[i])
                children = cells[2*i+1:2*i+3]
                assert sum(len(U)*(avg(g,U)-a)**2 for U in children) == (
                    sum(len(U)*avg(g,U)**2 for U in children)-len(cells[i])*a*a)
    # Moments of w(v)=chi(v)-chi(v/2)/8 for an even test profile.
    # Integration by parts multiplies the l-th moment by l.
    for l in range(4):
        profile_moment = 0 if l%2 else Q(2,l+1)
        assert l*(1-Q(2**(l+1),8))*profile_moment == 0
    for A,B in combinations((1,2,4,8),2):
        for a in (1,2,3,4,8):
            assert int(A<a<B) == int(A<a)-int(B<=a)
    for x in (Q(1,100),Q(1,10**6)):
        assert Q(1,4)+2*x*(1/(4*x)+Q(1,4)) < 1
    # Exact pulse intersections for signed primitive shifts. Enumerate the
    # breakpoints in a full period, including their boundary values.
    for c,b in (((1,2,3),(1,0,0)), ((-2,3,5),(1,1,0)), ((6,10,-15),(1,1,1))):
        assert dot(c,b)==1
        h = Q(1,200*sum(map(abs,b))*max(map(abs,c)))
        for v in (-h/2,Q(0),h/2):
            cuts = {Q(-1,2),Q(1,2)}
            for a in c:
                for z in range(-abs(a),abs(a)+1):
                    for t in ((z-v-h)/a,(z-v+h)/a):
                        if abs(t)<=Q(1,2):
                            cuts.add(t)
            ends = sorted(cuts)
            for u in cuts | {(x+y)/2 for x,y in zip(ends,ends[1:])}:
                coords = [v+a*u for a in c]
                hits = all(abs(x-round(x))<=h for x in coords)
                assert hits == all(abs(x)<=h for x in coords)
                if abs(u)<=h/(2*max(map(abs,c))):
                    assert hits
                if hits:
                    assert abs(u)<Q(1,4)
                    for k in (-3,-1,1,5):
                        assert abs(1/(k+u)-Q(1,k))<=Q(1,k*k)
    # Strict interior margin in the mixed sparse example.
    for c in (Q(1,15),Q(1,10000)):
        a = [Q(1,2)+c/2]*3+[c]
        assert max(a)+c/10 < Q(1,2)+c and 1 < sum(a) < 3*(Q(1,2)+c)-4*c/10


@test
def simultaneous_resets_and_variation():
    # Work before division of the selector by sqrt(W).
    for w in (1,2,3):
        for ends in combinations_with_replacement(range(6),2*w):
            for signs in product((-1,1),repeat=w):
                seq = [sum(signs[j] for j in range(w)
                           if ends[2*j]<=s<ends[2*j+1]) for s in range(5)]
                assert max(map(abs,seq))<=1
                assert sum(abs(a-b) for a,b in zip(seq,seq[1:]))<=2*w
                for mask in range(1,32):
                    sub = [x for j,x in enumerate(seq) if mask & (1<<j)]
                    assert sum((a-b)**2 for a,b in zip(sub,sub[1:]))<=8*w
    # Four monotone endpoints, with a common reset on each cell.
    cells = [frozenset(I) for h in range(4) for I in parts(8,h)]
    endpoints = list(combinations_with_replacement(range(5),4))
    for seed in range(32):
        e = [endpoints[(seed+13*x)%len(endpoints)] for x in range(8)]
        for d in (Q(1,2),Q(1,4),Q(1,16)):
            last, resets, lost = [], [], set()
            for i,I in enumerate(cells):
                s = (i+1).bit_length()-1
                h = last[(i-1)//2] if i else 0
                gap = {(x,j) for x in I for j in range(4) if h<e[x][j]<=s}
                if len(gap)>d*len(I):
                    assert lost.isdisjoint(gap)
                    lost.update(gap)
                    resets.append(I)
                    h = s
                last.append(h)
                for x in I:
                    a,b,c,t = e[x]
                    assert int(a<=h<b)+int(c<=h<t)<=1
                    if i:
                        assert last[(i-1)//2]<=h<=s
            for J in cells:
                assert d*sum(len(I) for I in resets if I<=J)<=4*len(J)
    # The columns below are signed point masses at 1, 2, 3 with
    # moments of orders 1, 2, 3 dual to the coordinate vectors.
    dual = ((Q(3),-Q(3,2),Q(1,3)),
            (-Q(5,2),Q(2),-Q(1,2)),
            (Q(1,2),-Q(1,2),Q(1,6)))
    for R in (2,5,41):
        for j,l in product(range(1,4),repeat=2):
            val = sum(c*(x*R)**l for x,c in enumerate(dual[j-1],1))
            assert val/R**j == int(l==j)
    for rho in (Q(201,100),Q(3),Q(50)):
        eps = (Q(1,2)-1/rho)/2
        assert 0<eps and Q(1,2)+eps<1-1/rho
    for k in range(-30,31):
        assert Q(1,max(1,abs(k))**2)<=Q(2,1+k*k)


@test
def variation_obstruction():
    # sin(2 pi b/4) on a uniform base-four digit. Convolution gives
    # the exact law of the sums without listing words of length 32.
    law = Counter({0: 1})
    for m in range(1,33):
        sums = Counter()
        for s,count in law.items():
            for x in (0,1,0,-1):
                sums[s+x] += count
        law = sums
        assert sum(law.values())==4**m
        assert 2*sum(s*s*v for s,v in law.items())==m*4**m
        assert sum(s**4*v for s,v in law.items())<=4*m*m*4**m
        assert 128*sum(v for s,v in law.items() if s>=0 and 4*s*s>=m)>=4**m
    for n in (1,4,8,16):
        # Doubled exponents in D^j a_v and D^j a_u.
        for u,v in combinations(range(n+1),2):
            for j in range(1,n+1):
                assert (2*(j-v)-1 < 0 < 2*(j-u)-1) == (u<j<=v)
    for K in range(2,12):
        M = 1
        while M<8*K*K:
            M *= 2
        for m in (1,2,4):
            assert M*M*m >= 4*K*K*(2*M*m)


@test
def document_references():
    s = Path(__file__).resolve().with_name('main.tex').read_text(encoding='utf8')
    tags = re.findall(r'\\tag\{([^}]+)\}', s)
    assert len(tags) == len(set(tags))
    assert set('M1 T L M3 M6 M11 M32 D D4 D6 D18 D33 D35 F P22 P23 P24 A4 A4b A32 A37'.split()) <= set(tags)
    assert s.count('{') == s.count('}')
    assert not re.search(r'/(?:Users|home|root|content)/',s) and 'C_N(Q)' not in s
    assert {'M*', '8.4', '8.5'} <= set(tags)
    assert sorted(re.findall(r'\\begin\{([^}]+)\}', s)) == sorted(re.findall(r'\\end\{([^}]+)\}', s))


if __name__=='__main__':
    for check in checks:
        check()
        print('PASS',check.__name__)
    print('All',len(checks),'finite check groups passed. Analytic estimates are outside this script.')
