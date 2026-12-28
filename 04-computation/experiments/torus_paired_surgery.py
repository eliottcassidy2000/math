"""Reproduce research/torus-paired-surgery.md (Python 3.10+, stdlib)."""
from itertools import permutations, product
from math import gcd
from torus_fano_stopping import Q, SEEDS, bits, reverse, prepare, literal, plane, count
from torus_return_heights import brute, apply, check, extend, strong, loop, prime, LUCAS

NEW = [
    ([106, 124, 89, 48, 97, 68, 8], 0, (69, 4, 164, 13)),
    ([414, 492, 504, 48, 482, 449, 393, 264, 8], 5, (483, 28, 1148, 91)),
]
W = ("AJBJBJBBJABAJBJ", "AJBJBJBBJAABJBJ")
TARGETS = (
    98877984264541448919959433636136328609333559733155129800151497,
    98877984264541892586524505944709034552556457090490801201783241,
)
CERTS = {
    98877984264541448919959433636136328609333559733155129800151497: (3, [2, 11779, 740581, 1416865513483280190830250295925421118220867159187863]),
    1416865513483280190830250295925421118220867159187863: (5, [2, 11, 41, 53, 149, 55259, 1741517371188760903, 2066945958758594595349]),
    1741517371188760903: (3, [2, 3, 11, 26386626836193347]),
    26386626836193347: (2, [2, 1019, 12947314443667]),
    12947314443667: (2, [2, 3, 23, 11827, 7932791]),
    2066945958758594595349: (2, [2, 3, 14670077, 434862259801]),
    434862259801: (11, [2, 3, 5, 383, 941, 2011]),
    98877984264541892586524505944709034552556457090490801201783241: (3, [2, 5, 131, 16586388053, 205254338111039078869939, 5542735450085989074128953]),
    205254338111039078869939: (3, [2, 3, 7, 53, 10738127, 8586944358319]),
    8586944358319: (6, [2, 3, 43, 47, 59, 1033, 1291]),
    5542735450085989074128953: (5, [2, 3, 17, 113, 120199, 333398341238329]),
    333398341238329: (7, [2, 3, 397, 11663809867]),
}
XS = tuple(t + 56*2**17 for t in (64884, 20712, 93468, 81468))
ROWS = (
    (589625153, 2735934164992),
    (594969277, 2777298915328),
    (588138875, 2718543794176),
    (585767307, 2711959785472),
)


def check_seeds():
    for board, root, row in NEW + SEEDS:
        check(strong(board) and brute(board, root) == row)
    for f, new, old in zip((1, 7), NEW, SEEDS[2:]):
        x = apply(new[2], "P")
        y = apply(old[2], "PPP")
        check(tuple(a-b for a, b in zip(x, y)) == (28*f, 0, 0, 0))
        # A nonzero next bit charges e and destroys the claimed offset.
        check(apply(new[2], "K")[0] - apply(old[2], "PPK")[0] == 24*f)
    print("Paired seed offsets after P and K verified")


def check_rows():
    h, u = ROWS[0]
    for k, (x, row) in enumerate(zip(XS, ROWS)):
        a, t = plane(SEEDS[2][2], x, 35)
        check(row == (a + (0 if k else 28), t))
        for f, (board, root, seed) in zip((1, 7), SEEDS[2:] if k else NEW):
            w = prepare(x, 35)
            if not k:
                check(w.startswith("PPP"))
                w = w[2:]
            check(apply(seed, w) == (f*row[0], 0, f*row[1], 13*f))
            for word in W:
                edits = w + "MK" + literal(word)
                b = loop(literal(word))[1]
                check(apply(seed, edits)[0] == f*count(row, b))
                check(strong(extend(board, root, edits)[0]))
    diffs = [(a-h, b-u) for a, b in ROWS[1:]]
    check(all(sum(col) == 0 for col in zip(*diffs)))
    check([a % 7 for a, b in diffs] == [2, 4, 1])
    check(all(b % 21 == 0 and (12*a+8*b) % 27 == 0 for a, b in diffs))
    (r, s), (v, w), _ = diffs
    det = r*w-v*s
    check(det == -2**21 * 3**3 * 7 * 13 * 19 * 321311)
    check(2*h + 6*u == 16416784240258 and (2*h + 6*u) % 1597 == 1582)
    print("Rows", ROWS)
    print("Differences", diffs, "determinant", det)


def old_pair(h, u):
    # No other old width can qualify because u >= 49*2**m.
    for idx in (0, 2):
        seed = SEEDS[idx][2]
        for m in range(u.bit_length()+1):
            rev, rem = divmod(2*seed[2]*2**m-u, 13)
            if rem == 0 and 0 <= rev < 2**m and plane(seed, reverse(rev, m), m) == (h, u):
                return True
    return False


def returns():
    D = {"".join(p): loop(literal("".join(p)))[1] for p in permutations("ABBJJ")}
    check(len(D) == 30 and min(D.values())*3 > Q)
    bank = {}
    for i, j, k in product(D, repeat=3):
        b = D[i] + D[j]*Q + D[k]*Q**2
        if b % 54 == 46:
            bank[i+j+k] = b
    check(len(bank) == 1000 and all((1+2*b) % 13 for b in bank.values()))
    check(bank[W[1]] - bank[W[0]] == 42*Q**2)
    return bank


def exact():
    LUCAS.update(CERTS)
    bank = returns()
    for word, p in zip(W, TARGETS):
        check(prime(p) and count(ROWS[0], bank[word]) == p)
        check(all(count(row, bank[word]) % 54 == p % 54 for row in ROWS))
        print(word, "prime", p)
        for f in (1, 7):
            N = f*p
            check(3*N < 2*Q**4)
            pairs = []
            for w, b in bank.items():
                A, B = 1+2*b, 1+3*b
                check(gcd(A, 2*B) == 1)
                h = N * pow(A, -1, 2*B) % (2*B)
                while h*(A+2*B) <= N:
                    u = (N-A*h)//(2*B)
                    check(not old_pair(h, u))
                    pairs.append((w, h, u))
                    h += 2*B
            check(pairs == [(word, f*ROWS[0][0], f*ROWS[0][1])])
            print("Multiplier", f, "unique positive register solution, absent from both old seeds")


def small_suffix():
    # Every short even-width suffix satisfying the linear congruence rule.
    total = 0
    for l in range(0, 13, 2):
        for y in range(2**l):
            tape = bits(y, l).translate(str.maketrans("01", "PK"))
            a = [apply((h, 0, u, 13), tape) for h, u in ROWS]
            check(all(sum(col) == 4*col[0] for col in zip(*a)))
            vals = [12*h + 8*u for h, _, u, _ in a]
            ok = all((z - vals[0]) % 27 == 0 for z in vals[1:])
            check(ok == ((y - (2**l-1)//3) % 3 == 0))
            check(not old_pair(a[0][0], a[0][2]))
            total += 1
    print("Checked suffixes of all even widths 0 through 12", total)


if __name__ == "__main__":
    check_seeds()
    check_rows()
    exact()
    small_suffix()
