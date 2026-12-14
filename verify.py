"""Reconstruct the trace quotients. No files, imports from the project, or network."""
from functools import reduce
from itertools import combinations
from operator import xor

if not __debug__:
    raise SystemExit("Verification requires assertions. Disable Python optimization.")


def add(values):
    return reduce(xor, values, 0)


def eliminate(vectors):
    """Return rank and a basis of binary relations (bit masks on input indices)."""
    pivots, kernel = {}, []
    for j, word in enumerate(vectors):
        mask = 1 << j
        while word:
            i = word.bit_length()
            if i not in pivots:
                pivots[i] = word, mask
                break
            v, u = pivots[i]
            word ^= v
            mask ^= u
        else:
            kernel.append(mask)
    return len(pivots), kernel


def rank(rows):
    return eliminate(rows)[0]


class Field:
    def __init__(self, modulus):
        self.m = m = modulus.bit_length() - 1
        self.M = M = 1 << m
        self.bits = [1 << i for i in range(m)]
        # A cycle through every nonzero residue proves the quotient is a field.
        self.E = []
        v = 1
        for _ in range(M-1):
            self.E.append(v)
            v = (2*v) ^ (modulus if 2*v >= M else 0)
        assert v == 1 and set(self.E) == set(range(1, M))
        self.log = {v: i for i, v in enumerate(self.E)}
        self.tr = [self.poly(x, self.bits) for x in range(M)]
        assert set(self.tr) == {0, 1}

    def power(self, x, j):
        if not x:
            assert j >= 0
            return int(j == 0)
        return self.E[j*self.log[x] % (self.M-1)]

    def poly(self, x, exps):
        return add(self.power(x, j) for j in exps)

    def mul(self, x, y):
        return self.E[(self.log[x]+self.log[y]) % (self.M-1)] if x and y else 0

    def product(self, terms):
        return reduce(self.mul, terms, 1)

    def loc(self, roots, x):
        return self.product(x ^ y for y in roots)

    def adj(self, a, b, v):
        """B(v,w) = Tr(adj(v)*w)."""
        p, t = self.power, self.mul
        return (t(a, p(v, 2)) ^ p(t(a, v), self.M//2)
                ^ t(b, p(v, 4)) ^ p(t(b, v), self.M//4))

    def check_local(self, a, b, z):
        assert z and self.adj(a, b, z) == 0
        assert rank(self.adj(a, b, v) for v in self.bits) == self.m-1


def moments(F, sites, r):
    for index, ell in enumerate((2, 4)):
        for j in sorted({u + ell*v for u in range(r) for v in range(r)}):
            assert add(F.mul(data[index], F.power(x, j)) for x, data in sites.items()) == 0


def witness(F, sites, r, support, scalar=None, target=None):
    L = sorted(support)
    assert len(L) == r+1 == len(set(L)) and set(L) <= sites.keys()
    den = [F.loc(set(L)-{x}, x) for x in L]
    w = [F.power(d, -1) for d in den]
    z = [sites[x][2] for x in L]
    if scalar is None:
        scalar = next(c for c in range(1, F.M)
                      if not any(F.tr[F.product((c, y, v))] for y, v in zip(w, z)))
    t = [F.mul(scalar, y) for y in w]
    assert all(t) and all(not F.tr[F.mul(y, v)] for y, v in zip(t, z))
    if target is not None:
        assert t == target
    for j in range(r):
        assert not add(F.mul(y, F.power(x, j)) for x, y in zip(L, t))
    return dict(zip(L, t)), scalar


def matrices(F, sites, r, logical, extra=0):
    """Pack labels v/z modulo 1, and dual functionals in the matching dual basis."""
    points = sorted(sites)
    h = F.m-1
    dot = lambda u, v: (u & v).bit_count() % 2
    basis = {}
    # For each local functional find its unique label in the quotient.
    for x, (a, b, z) in sites.items():
        F.check_local(a, b, z)
        pairs = {}
        for label in range(1 << h):
            v = F.mul(label << 1, z)
            y = F.adj(a, b, v)
            dual = sum(F.tr[F.product((y, z, u))] << i for i, u in enumerate(F.bits[1:]))
            pairs[dual] = label
        assert len(pairs) == 1 << h
        basis[x] = pairs

    def blockdual(x, v):
        a, b, z = sites[x]
        y = F.adj(a, b, v)
        return sum(F.tr[F.product((y, z, u))] << i for i, u in enumerate(F.bits[1:]))

    def pack(items):
        return sum(v << (h*i) for i, v in enumerate(items))

    def word(vals):
        dual = [blockdual(x, v) for x, v in zip(points, vals)]
        labels = [basis[x][d] for x, d in zip(points, dual)]
        assert labels == [F.mul(v, F.power(sites[x][2], -1)) >> 1 for x, v in zip(points, vals)]
        return pack(labels), pack(dual)

    rows = [word([F.mul(u, F.power(x, j)) for x in points])
            for j in range(r) for u in F.bits]
    raw = rank(l for l, d in rows)
    assert raw == F.m*r-1
    if h == 4:
        endomorphisms([l for l, _ in rows], len(points))
    ld = [sum(F.tr[F.product((logical.get(x, 0), sites[x][2], u))] << i
              for i, u in enumerate(F.bits[1:])) for x in points]
    logrow = pack(basis[x][d] for x, d in zip(points, ld))
    assert {x for x, d in zip(points, ld) if d} == logical.keys()
    cut = pack((1 << h)-1 if x in logical else 0 for x in points)
    cutrank = rank(l & cut for l, d in rows)
    assert rank(l & ~cut for l, d in rows) == raw

    outside = [i for i, x in enumerate(points) if x not in logical]
    for j in range(extra):
        block = outside[10*j:10*j+10]
        assert len(block) == 10
        indices = [i*h+t for i in block for t in range(h)]
        cols = [sum(((d >> k) & 1) << i for i, (l, d) in enumerate(rows)) for k in indices]
        rel = eliminate(cols)[1][0]
        label = sum(((rel >> i) & 1) << k for i, k in enumerate(indices))
        vals = [F.mul(((label >> (i*h)) & ((1 << h)-1)) << 1, sites[x][2])
                for i, x in enumerate(points)]
        rows.append(word(vals))
        assert rows[-1][0] == label
        print("  extra check (site, representative)", [(x, v) for x, v in zip(points, vals) if v])

    assert not any(dot(l, d) for l, _ in rows for _, d in rows)
    assert not any(dot(logrow, d) or dot(l, pack(ld)) for l, d in rows)
    final = rank(l for l, _ in rows)
    assert final == raw+extra and rank([l for l, _ in rows]+[logrow]) == final+1
    s = h//2
    assert final % s == 0
    print(f"n={len(points)} raw={raw} final={final} k={len(points)-final//s} "
          f"support={sorted(logical)} cut={cutrank}")
    return cutrank


def endomorphisms(rows, n):
    """Enforce (row times block matrix) dot relation = 0 for every row and relation."""
    cols = [sum(((row >> j) & 1) << i for i, row in enumerate(rows)) for j in range(4*n)]
    relations = eliminate(cols)[1]
    assert len(relations) == 4*n-24
    # Four consecutive variables give one output bit as a function of the input.
    def constraint(row, relation):
        return sum(((row >> (j//4*4)) & 15) << (4*j)
                   for j in range(4*n) if (relation >> j) & 1)
    d = 16*n-rank(constraint(row, rel) for row in rows for rel in relations)
    assert d == 1
    print(f"n={n} block endomorphism dimension={d}")


def parity(F):
    """Solve all commutation equations on arbitrary forms killing the vector 1."""
    # At each site use quotient coordinates u, u^2, u^3, u^4 modulo constants.
    wedges = []
    for x in range(32):
        inputs = [F.mul(F.power(x, j), y) for j in range(5) for y in F.bits]
        cols = [sum(((v >> i) & 1) << k for k, v in enumerate(inputs)) for i in range(1, 5)]
        for l, h in combinations(cols, 2):
            wedges.append(sum((((l >> i) & 1)*h ^ ((h >> i) & 1)*l) << (25*i)
                              for i in range(25)))
    d, basis = eliminate(wedges)
    assert d == 136 and len(basis) == 56

    def pf_sum(v):
        # Ordered edges 01,02,03,12,13,23. Pair each with its opposite.
        return sum(((v >> (6*x+i)) & (v >> (6*x+5-i)) & 1)
                   for x in range(32) for i in range(3)) % 2

    assert not any(pf_sum(v) for v in basis)
    assert not any(pf_sum(v ^ w) for v, w in combinations(basis, 2))
    print(f"parity equations rank={d} nullity={len(basis)}")


def quartics():
    F = Field(37)
    parity(F)
    p, mul, tr = F.power, F.mul, F.tr
    for a in range(32):
        for b in range(32):
            c = a ^ b ^ p(b, 16)
            assert (F.adj(a, b, 1) == 0) == (c in (0, 1))
            if c in (0, 1):
                phi = p(a, 10) ^ p(b, 6) ^ mul(p(b, 16), p(a, 4))
                assert phi == tr[p(b, 5)] ^ (c * (1 ^ tr[b]))
                assert phi == int(rank(F.adj(a, b, v) for v in F.bits) == 4)
    I, J = (6, 7, 12, 14, 18), (9, 10, 12, 14)
    terms = [(2, I, 8, I), (2, J, 4, J), (16, J, 4, I)]
    parts = [add(1 << ((a*u+b*v) % 31) for u in A for v in B) for a, A, b, B in terms]
    assert add(parts) == 1
    assert [[i for i in range(31) if mask >> i & 1] for mask in parts] == [
        [0, 1, 2, 3, 6, 10, 12, 13, 14, 15, 16, 18, 24, 25, 27, 29, 30],
        [4, 10, 12, 18, 22, 23, 25, 27],
        [1, 2, 3, 4, 6, 13, 14, 15, 16, 22, 23, 24, 29, 30]]
    for n, target, expected in [(30, [11, 11, 31, 31, 20, 20], 21),
                                (31, [11, 29, 22, 22, 29, 11], 22),
                                (32, [20, 20, 31, 31, 11, 11], 21)]:
        sites = {}
        for x in range(32-n, 32):
            if n == 30:
                y = p(x, 2) ^ x
                b = F.poly(y, (5, 4))
                a = b ^ p(b, 16) ^ tr[p(y, 3)]
                assert a == F.poly(x, (16, 6, 5, 4, 3, 1))
                assert b == F.poly(x, (10, 9, 8, 6, 5, 4))
                sites[x] = a, b, 1
            elif n == 31:
                a, b = F.poly(x, I), F.poly(x, J)
                assert a ^ b ^ p(b, 16) == tr[p(x, 5)]
                sites[x] = mul(a, p(x, -3)), mul(b, p(x, -5)), x
            else:
                sites[x] = 1, 0, 1
        moments(F, sites, 5)
        logical, _ = witness(F, sites, 5, list(sites)[:6], 4, target)
        assert matrices(F, sites, 5, logical) == expected


def boundary():
    F = Field(131)
    U = {x for x in range(128) if not F.poly(x, (8, 4, 1))}
    t = min(U-{0})
    assert len(U) == 8 and t == 30 and {x ^ t for x in U} == U
    for O in ({0, t}, {0}):
        S = U-O
        r = len(S)+1
        sites = {}
        for x in sorted(set(range(128))-O):
            z = F.power(F.loc(O, x), -1) if x in S else F.loc(S, x)
            sites[x] = F.power(z, -3), 0, z
        moments(F, sites, r)
        if len(O) == 2:
            pairs = sorted(x for x in sites if x not in U and x < (x ^ t))
            L = {y for x in pairs[:4] for y in (x, x ^ t)}
        else:
            v = min(set(sites)-U)
            L = S | {v, v ^ t}
        logical, c = witness(F, sites, r, L)
        assert U == {0, 30, 46, 48, 76, 82, 98, 124}
        if r == 7:
            assert L == {1, 2, 3, 4, 26, 28, 29, 31} and c == 16
        else:
            assert L == {1, 30, 31, 46, 48, 76, 82, 98, 124} and c == 29
        print(f"GF(128) r={r} scalar={c} U={sorted(U)}")
        matrices(F, sites, r, logical, extra=2 if r == 8 else 0)


def lift(modulus, r, e, b2):
    F = Field(modulus)
    M, m = F.M, F.m
    h, s = (m-e+1)//2, (m-1)//2
    assert 5*(r-1) < (1 << (m-h))-1
    coeff = {}
    for b in (1, b2, 1 ^ b2):
        assert b and F.tr[F.power(b, (M-2)//3)] == 1
        a = b ^ F.power(b, M//2)
        F.check_local(a, b, 1)
        coeff[b] = a, b, 1
    sites = {}
    for x in range(1 << e, M):
        y = x >> e
        b = int(bool(y % (1 << h))) ^ (b2 if y >> h else 0)
        sites[x] = coeff[b]
    moments(F, sites, r)
    n = len(sites)
    assert n > M//2+2*(r-1) and n-2*(r-1) > r+1
    logical, c = witness(F, sites, r, range(2, r+3))
    b = m*r-1  # kernel lemma, not a matrix computation
    assert b % s == 0
    print(f"m={m} n={n} k={n-b//s} by kernel lemma, support={sorted(logical)} scalar={c}")


def small_field():
    # A split octic must have seven nonzero roots. Test all coefficient triples.
    F = Field(37)
    for a in range(32):
        for b in range(32):
            counts = [0]*32
            for x in range(1, 32):
                c = F.power(x, 7) ^ F.mul(a, F.power(x, 4)) ^ F.mul(b, F.power(x, 3))
                counts[c] += 1
            assert max(counts[1:]) < 7
    print("GF(32) no split separable octic of the required shape")


if __name__ == "__main__":
    small_field()
    quartics()
    boundary()
    lift(529, 5, 1, 32)
    for e in (0, 1):
        lift(2053, 6, e, 1354)
        lift(8219, 13, e, 8)
