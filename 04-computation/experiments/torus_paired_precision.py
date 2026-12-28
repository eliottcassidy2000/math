"""Finite checks for research/torus-paired-precision.md (Python 3.10+, stdlib)."""
from torus_paired_surgery import NEW, SEEDS, Q, returns, old_pair, literal, LUCAS
from torus_fano_stopping import check, apply, prepare, plane, count, prime

CERTS = {
    7242182725625778494775780792913823361717485446597684104550883: (2, [2, 794473, 4983047, 914671941145887547023921268187375136877122596911]),
    914671941145887547023921268187375136877122596911: (3, [2, 3, 5, 78945366164079937867, 386204614486105353990022091]),
    78945366164079937867: (2, [2, 3, 61, 149, 1447635716508599]),
    1447635716508599: (7, [2, 61, 521, 22775175679]),
    386204614486105353990022091: (7, [2, 5, 7, 3571, 1545003858407430307597]),
    1545003858407430307597: (2, [2, 3, 23, 243384350725808177]),
    243384350725808177: (3, [2, 31, 67, 7323794858143]),
    7323794858143: (5, [2, 3, 7, 58125356017]),
    7242182725625810990527092826153393721819639651442145694542307: (2, [2, 311, 1429, 257779818407788955038873187, 31608068021741377700668222601]),
    257779818407788955038873187: (2, [2, 61, 4672573, 14733703, 30691709327]),
    31608068021741377700668222601: (11, [2, 5, 19, 2574601, 3230757945522573227]),
    3230757945522573227: (2, [2, 37, 15161, 2879684134009]),
    2879684134009: (26, [2, 3, 11, 10907894447]),
}
TS = (4119480, 4740888, 5575680, 1965570)
WS = ("ABJBJBJJBABABJJ", "ABJBJBJJBAABBJJ")
PS = (
    7242182725625778494775780792913823361717485446597684104550883,
    7242182725625810990527092826153393721819639651442145694542307,
)


def readings(y, m):
    rows = []
    for k, t in enumerate(TS):
        x = t + (y << 24)
        h, u = plane(SEEDS[2][2], x, 24+m)
        h += 28*(k == 0)
        w = prepare(x, 24+m)[0 if k else 2:]
        for f, (_, _, seed) in zip((1, 7), SEEDS[2:] if k else NEW):
            a, e, b, g = apply(seed, w)
            check((a, b, g) == (f*h, f*u, f*13))
            if not m:
                check(e == 0)
        rows.append((h, u))
    h, u = rows[0]
    check(sum(a for a, b in rows) == 4*h and sum(b for a, b in rows) == 4*u)
    check([(a-h) % 7 for a, b in rows] == [0, 1, 2, 4])
    check(all((a-h) % 54 == (b-u) % 189 == 0 for a, b in rows))
    return rows


def main():
    LUCAS.update(CERTS)
    v = readings(0, 0)
    check(v[0][1] % 13 == 4)
    print("Prepared rows", v)
    for i in range(9):
        for y in range(2**i):
            readings(y, i)
    print("All 511 continuations through length eight agree in both registers mod 27")
    rows = readings(61, 7)
    print("Final rows", rows)
    check(all(h % 54 == 1 for h, u in rows))
    D = 2*rows[0][0]+6*rows[0][1]
    check(D == 1202424929018 and D % 1597)
    bank = returns()
    for p, w in zip(PS, WS):
        check(prime(p) and count(rows[0], bank[w]) == p)
        check(all(count(row, bank[w]) % 54 == 29 for row in rows))
        for f in (1, 7):
            N = f*p
            check(3*N < 2*Q**4)
            solutions = []
            for key, b in bank.items():
                A, B = 1+2*b, 1+3*b
                h = N*pow(A, -1, 2*B) % (2*B)
                while (A+2*B)*h <= N:
                    u = (N-A*h)//(2*B)
                    check(not old_pair(h, u))
                    solutions.append((key, h, u))
                    h += 2*B
            check(solutions == [(w, f*rows[0][0], f*rows[0][1])])
        print("Prime and sevenfold partner verified outside old family", w, p)
    check(PS[1]-PS[0] == 42*Q**2*D)


if __name__ == "__main__":
    main()
