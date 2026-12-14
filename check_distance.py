"""Distance check for the three quartic codes (n = 30, 31, 32).

Independent of the interpolation proof, not of the construction: it runs verify.py's code to obtain
the generator rows (label vector, dual vector), then checks that they determine a nondegenerate
alternating form at every site, that the 24 independent generators commute under it, and searches
ALL sets of five sites exhaustively for a nonzero word of the dual (normalizer) supported on them.
None exists, so the codes are pure with distance at least 6. It also finds a weight-6 dual word on a
support that carries no nonzero stabilizer, so the distance is exactly 6.
Run: python3 -I -B check_distance.py   (Python 3.10+, about 10 seconds)
"""
import io, contextlib, itertools, pathlib

if not __debug__:
    raise SystemExit("This check requires assertions. Disable Python optimization.")

H = 4  # label bits per site


def load_rows():
    src = pathlib.Path(__file__).with_name("verify.py").read_text()
    marker = "    final = rank(l for l, _ in rows)\n"
    assert src.count(marker) == 1
    src = src.replace(marker, "    CAPTURE.append((len(points), [(l, d) for l, d in rows]))\n" + marker)
    ns = {"__name__": "verify_capture", "CAPTURE": []}
    exec(compile(src, "verify.py", "exec"), ns)
    with contextlib.redirect_stdout(io.StringIO()):
        ns["quartics"]()
    return ns["CAPTURE"]


def bits(x, i):
    return (x >> (H * i)) & 15


def rank_rows(rows):
    piv, r = {}, 0
    for w in rows:
        while w:
            t = w.bit_length()
            if t in piv:
                w ^= piv[t]
            else:
                piv[t] = w
                r += 1
                break
    return r


def solve_gram(ls, ds):
    G = []
    for a in range(4):
        eqs = [(l, (d >> a) & 1) for l, d in zip(ls, ds)]
        sols = [g for g in range(16) if all(bin(g & l).count("1") % 2 == b for l, b in eqs)]
        if len(sols) != 1:
            return None
        G.append(sols[0])
    return G


def apply(G, l):
    return sum((bin(G[a] & l).count("1") % 2) << a for a in range(4))


def pair(G, u, v):
    return bin(u & apply(G, v)).count("1") % 2


def main():
    for n, rows in load_rows():
        keep, piv = [], {}
        for l, d in rows:  # the 25 evaluation rows span rank 24
            w = l
            while w:
                t = w.bit_length()
                if t in piv:
                    w ^= piv[t]
                else:
                    piv[t] = w
                    keep.append((l, d))
                    break
        L = [r[0] for r in keep]
        D = [r[1] for r in keep]
        k = len(keep)
        assert k == 24, k
        Gs = []
        for x in range(n):
            G = solve_gram([bits(l, x) for l in L], [bits(d, x) for d in D])
            assert G is not None, ("local form not determined", x)
            assert all(pair(G, u, u) == 0 for u in range(16)), ("not alternating", x)
            assert rank_rows(G) == 4, ("degenerate form", x)
            Gs.append(G)
        for i in range(k):
            for j in range(k):
                assert sum(pair(Gs[x], bits(L[i], x), bits(L[j], x)) for x in range(n)) % 2 == 0
        assert rank_rows(L) == k
        F = [[apply(Gs[x], bits(L[j], x)) for x in range(n)] for j in range(k)]

        def deficient(S):
            cols = []
            for j in range(k):
                w = 0
                for t, x in enumerate(S):
                    w |= F[j][x] << (4 * t)
                cols.append(w)
            return rank_rows(cols) < 4 * len(S)

        bad = sum(deficient(S) for S in itertools.combinations(range(n), 5))
        total = sum(1 for _ in itertools.combinations(range(n), 5))
        witness = next(S for S in itertools.combinations(range(n), 6) if deficient(S))
        assert bad == 0
        comp = [x for x in range(n) if x not in witness]
        assert rank_rows(sum(bits(l, x) << (4 * t) for t, x in enumerate(comp)) for l in L) == k, \
            "a nonzero stabilizer lives on the weight-6 support"
        print(f"n={n} k={n - k // 2}: {k} independent commuting generators, {total} five-site supports "
              f"checked, none carries a nonzero dual word; a weight-6 dual word exists on sites {witness}. "
              f"Pure distance 6.")


if __name__ == "__main__":
    main()
