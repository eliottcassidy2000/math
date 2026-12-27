"""Exact checks for research/torus-fano-stopping.md (Python 3.10+, stdlib)."""
from collections import Counter
from fractions import Fraction as F
from itertools import permutations, product

from torus_return_heights import apply, brute, check, extend, loop, strong, prime, LUCAS
from torus_return_digits import TRIPLES
from torus_free_binary_starts import P


SEEDS = [
    ([54, 44, 24, 49, 34, 4], 5, (29, 11, 31, 13)),
    ([238, 220, 184, 240, 225, 66, 132, 32], 7, (203, 77, 217, 91)),
    ([118, 92, 120, 113, 32, 66, 16], 4, (41, 13, 41, 13)),
    ([486, 476, 504, 465, 481, 330, 128, 288, 64], 6, (287, 91, 287, 91)),
]
Q = 25366448111847648
DIGITS = dict(zip("ABJ", TRIPLES[0]))
CHILD, PARENTS = 769, (674, 707, 926)
CERTIFICATES = {
    2727209627772890174134634947448209824733334618634472267841524571089: (23, [2, 3, 11, 13, 173, 4817, 262069, 2425793, 8233351559, 153191622971, 594617148489803779323749]),
    153191622971: (2, [2, 5, 4507, 3398971]),
    594617148489803779323749: (2, [2, 368268689, 403657143717833]),
    403657143717833: (3, [2, 50457142964729]),
    50457142964729: (3, [2, 146543, 43039537]),
    2727209627772902366597388157321992246993024832579284393182611282897: (5, [2, 3, 13, 31, 43, 97, 439, 701, 14327, 27701, 65870621, 4201525888267491745415667676847815883]),
    4201525888267491745415667676847815883: (2, [2, 11, 683579683, 1131548596439, 246900521017763]),
    1131548596439: (7, [2, 13, 953, 45667471]),
    246900521017763: (2, [2, 29, 47, 197, 1523, 301877]),
}


def literal(w):
    return "".join(DIGITS[c] for c in w)


def bits(x, m):
    check(0 <= x < 2**m)
    return format(x, f"0{m}b")[::-1] if m else ""


def reverse(x, m):
    return int(bits(x, m) or "0", 2)


def prepare(x, m):
    return "P" + bits(x, m).translate(str.maketrans("01", "PK"))


def plane(row, x, m):
    h, _, u, g = row
    return h + 2*u*x - g*P(x), 2*u*2**m - g*reverse(x, m)


def count(pair, b):
    h, u = pair
    return (1+2*b)*h + 2*(1+3*b)*u


def test_inputs():
    for i, (board, root, row) in enumerate(SEEDS):
        check(strong(board) and brute(board, root) == row)
        if i % 2:
            check(row == tuple(7*a for a in SEEDS[i-1][-1]))
        for m in range(10):
            for x in range(2**m):
                w = prepare(x, m)
                h, u = plane(row, x, m)
                check(apply(row, w)[::2] == (h, u))
                L = h + 2*u
                check(apply(row, w+"MK") == (L, h, L, h))
                if m <= 1:
                    T, r = extend(board, root, w+"MK")
                    check(strong(T) and brute(T, r) == (L, h, L, h))
    print("Four strong seeds and all widths 0..9 by recurrence, 0..1 by subset paths")


def label_prime(d):
    p = 1597
    check(prime(p))
    check(len({pow(42, t, p) for t in range(p-1)}) == p-1)
    check(Q % p == pow(42, 384, p) == 287)
    check(pow(Q, 133, p*p) == 1 + 614*p)
    labels = {(384*i % 57, 384*i % 28) for i in range(133)}
    check(labels == set(product(range(0, 57, 3), range(0, 28, 4))))
    check((384 % 57, 384 % 28) == (42, 20))
    check((7*384 % 57, 7*384 % 28) == (9, 0))
    sums = {0}
    for i in range(13):
        sums |= {(v+pow(Q, i, p)) % p for v in sums}
        if i == 11:
            check(len(sums) == 1581)
    check(len(sums) == p)
    print("Order of Q mod 1597", len(labels), "thirteen swap subset sums cover all")
    for k in (3, 4, 5):
        n = p*3**k
        v = {0: 1}
        for i in range(k):
            delta = [b//2*pow(Q, i, n) % n for b in d.values()]
            w = [0]*n
            for t, c in v.items():
                for z in delta:
                    w[(t+z) % n] += c
            v = {t: c for t, c in enumerate(w) if c}
        check(sum(v.values()) == 30**k)
        if k < 5:
            a = Counter(t % 3**k for t in v)
            hits = [a[r] for r in range(23, 3**k, 27)]
            check(hits == ([746] if k == 3 else [1592]*3))
            print("Blocks", k, "hits per lift of 23", hits)
        else:
            check((len(v), min(v.values()), max(v.values())) == (388071, 29, 104))
            print("Five blocks, all ternary and prime residues", len(v),
                  "min", min(v.values()), "max", max(v.values()))


def test_letters():
    check([loop(w) for w in DIGITS.values()] ==
          [(1, 28, 78), (1, 30, 82), (1, 81152, 219922)])
    d = {}
    for perm in sorted(set(permutations("ABBJJ"))):
        block = "".join(perm)
        sign, b, q = loop(literal(block))
        check(sign == 1 and q == Q and b % 14 == 0)
        d[block] = b
    check(Q % 9 == 6 and Q % 13 == 0 and len(set(d.values())) == 30)
    check(Counter(v//2 % 3 for v in d.values()) == {0: 10, 1: 10, 2: 10})
    check(2*F(min(d.values()), Q) > F(726, 1000))
    check(2*F(max(d.values()), Q-1) + F(1, Q) < F(742, 1000))
    words = {}
    counts = Counter()
    for first, second, third in product(d, repeat=3):
        b = d[first] + Q*d[second] + Q**2*d[third]
        counts[b//2 % 27] += 1
        if b//2 % 27 == 23:
            words[first+second+third] = b
    check(counts == {z: 1000 for z in range(27)})
    hist = Counter((1+2*b) % 13 for b in words.values())
    check(hist == {5: 600, 12: 300, 1: 100})
    pairs = [(w, w[:10]+"AB"+w[12:]) for w in words if w[10:12] == "BA"]
    check(len(pairs) == 147 and all(words[v]-words[w] == 42*Q**2 for w, v in pairs))
    cost = 2*4*10**14*14*F(1000, 726)*F(30, Q)**3/(1-F(30, Q))
    check(cost < F(1, 10**27))
    print("Address 23 has 1000 words, A mod 13", dict(sorted(hist.items())))
    print("Last-block BA -> AB pairs", len(pairs), "density bound below 10^-27")
    label_prime(d)
    return words


def test_window():
    t = (CHILD, *PARENTS)
    columns = (t, tuple(reverse(v, 10) for v in t), tuple(P(v) for v in t))
    check(columns[1] == (515, 277, 781, 487))
    check(columns[2] == (386, 180, 538, 440))
    check(all(3*c[0] == sum(c[1:]) for c in columns))
    check(len({i % 7 for i in columns[1]}) == 1)
    check({(6*(i-CHILD)+P(i)-P(CHILD)) % 7 for i in PARENTS} == {1, 2, 4})
    for a in range(7):
        check({(a+2*reverse(i, 3)) % 7 for i in range(8)} == set(range(7)))
    # Without a spacer, adjacency can spoil the coordinate identity.
    check(sum(P(2*i+1) for i in PARENTS) != 3*P(2*CHILD+1))
    print("All three averages, every prefix residue, missing-spacer negative control")


def test_tree(words):
    m, x = 50, 716902385692689
    keys = ("ABJBJJBBJABAJJB", "ABJBJJBBJAABJJB")
    LUCAS.update(CERTIFICATES)
    roots = []
    for key in keys:
        b = words[key]
        raw = literal(key)
        check(loop(raw) == (1, b, Q**3))
        seen = set()

        def visit(y, depth):
            check(y not in seen)
            seen.add(y)
            pair = plane(SEEDS[0][-1], y, m)
            H = count(pair, b)
            for f, (board, root, row) in zip((1, 7), SEEDS[:2]):
                w = prepare(y, m) + "MK" + raw
                check(apply(row, w)[0] == f*H)
                if not depth:
                    T, r = extend(board, root, w)
                    check(strong(T))
                    print("Root board order", len(T), "multiplier", f)
            if depth < 3:
                s = 15*depth + 4
                check(((y >> (s-1)) & 4095) == 2*CHILD)
                check((62*2**s + reverse(y % 2**s, s)) % 7 == 6)
                v = [visit(y + ((i-CHILD) << s), depth+1) for i in PARENTS]
                check(sum(v) == 3*H and {(h-H) % 7 for h in v} == {1, 2, 4})
            return H

        p = visit(x, 0)
        check(prime(p) and len(seen) == 40)
        roots.append(p)
        print(key, "prime", p, "physical paired nodes", len(seen))
    h, u = plane(SEEDS[0][-1], x, m)
    D = 2*h + 6*u
    check(roots[1]-roots[0] == 42*D*Q**2)
    print("Shared scale D", D, "swap gain", 42*D*Q**2)


if __name__ == "__main__":
    test_inputs()
    test_window()
    test_tree(test_letters())
