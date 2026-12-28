"""Exact checks of the body formula, calibration and physical trees, stdlib 3.10+."""
from fractions import Fraction as F
from itertools import product
from functools import reduce
from math import gcd
from pathlib import Path
import json
import sys

from chan_pak_primitive_port_growth import profile, join, ONE, certificate, columns
from torus_return_heights import check, brute, apply, loop, extend, prime, LUCAS, strong
from torus_fano_stopping import SEEDS, Q, literal, prepare
from torus_paired_precision import TS
from torus_paired_surgery import NEW


CERTS = {
    276590421916015638363543191375587899891122642599889596518720796160477572862638032982867: (3, [2, 3, 19, 3547, 9293, 1579867, 6686843, 11124977, 142921099, 4382057144604418815951805571946457313872065254053]),
    4382057144604418815951805571946457313872065254053: (2, [2, 3, 167, 257, 5189, 34171151639, 47984824397279183310008246279]),
    47984824397279183310008246279: (13, [2, 23992412198639591655004123139]),
    23992412198639591655004123139: (2, [2, 73, 187462339717, 876611220417509]),
    876611220417509: (2, [2, 59, 139, 26722692977]),
    276590421916016531961435171647067949732235306946815342651165739892680308191486599066451: (3, [2, 3, 5, 383, 541, 12647, 4560527, 154293378548664043220469531207736313592051610117748824685932791932449]),
    154293378548664043220469531207736313592051610117748824685932791932449: (23, [2, 3, 1201, 864079, 82758658877, 2079331076349695862025449414656929777923262529]),
    2079331076349695862025449414656929777923262529: (3, [2, 2381, 389201297, 35059845347327409111074514706261]),
    35059845347327409111074514706261: (2, [2, 3, 5, 7, 2441, 58699, 83226989121515085881]),
    83226989121515085881: (3, [2, 5, 11, 479, 1451, 28751, 9465763]),
}
NEUTRAL = (profile([2, 20, 9, 35, 77, 23, 47], 17),
           profile([2, 20, 33, 7, 45, 75, 31], 33))
END = profile([16, 1, 3, 7, 14], 2)
WORDS = ("AJBJBBJJBABABJJ", "AJBJBBJJBAABBJJ")


def pair(body):
    g, f, p, q, s, t, e = body
    return 29*g + 62*p - 13*e, 49*f + 13*(g+q)


def attached(core, root, rows, tag):
    board, r = extend(core, root, "P")
    n = len(board)
    board = [a | ((((1 << len(rows))-1) ^ (tag if i == r else 0)) << n)
             for i, a in enumerate(board)]
    board += [(a << n) | ((tag >> i & 1) << r) for i, a in enumerate(columns(rows))]
    columns(board)
    return board


def edge_join(left, i, right, j):
    # One more sink on the left, converse on the right, one reversed edge.
    left, i = extend(left, i, "P")
    n = len(left)
    full = ((1 << len(right))-1) << n
    rows = [v | full for v in left] + [v << n for v in columns(right)]
    rows[i] ^= 1 << (n+j)
    rows[n+j] ^= 1 << i
    columns(rows)
    return rows


def explicit(key, variant, p):
    # The right child and the left body are kept in their own orders.
    right, root, _ = NEW[0]
    right, root = extend(right, root, prepare(TS[0]+(64 << 24), 31)[2:])
    pieces = [([2, 20, 33, 7, 45, 75, 31], 33)]*3
    pieces += [([2, 20, 9, 35, 77, 23, 47], 17)]*4
    pieces += [([16, 1, 3, 7, 14], 2), ([0], 0)]
    rows, tag = [], 0
    for part, tags in pieces:
        n = len(rows)
        tag |= tags << n
        rows = [v | (((1 << len(part))-1) << n) for v in rows] + [v << n for v in part]
    board, r, _ = SEEDS[variant]
    board = attached(board, r, rows, tag)
    board, r = extend(board, r, "MK"+literal(key)+"M")
    result = edge_join(board, r, right, root)
    check(strong(result))
    return {"blocks": key, "multiplier": [1, 7][variant], "height": str(p*[1, 7][variant]),
            "order": len(result), "outmasks_hex": [format(z, "x") for z in result]}


def test_join():
    boards = [([2, 4, 1], 0), ([2, 12, 9, 1], 1), ([6, 4, 0], 1)]
    for (x, i), (y, j) in product(boards, repeat=2):
        a, c = brute(x, i)[::2]
        r, u = brute(y, j)[::2]
        check(brute(edge_join(x, i, y, j), i)[0] == a*r+2*c*u)
    print("Nine one-edge joins checked by subset path counts")


def small():
    for T in ([0], [2, 4, 1], [2, 12, 9, 1]):
        for mask in range(1 << len(T)):
            h, v = pair(profile(T, mask))
            for scale, (board, r, _) in zip([1, 7], SEEDS[:2]):
                check(brute(attached(board, r, T, mask), r)[::2] == (scale*h, scale*v))
    print("Body transfer by independent subset paths, both seeds and 26 masks")
    for w in ((3, 3, 1, 1, 1), (3, 1, 1, 1, 1, 1, 1)):
        levels = [[] for _ in range(10)]
        for row in product((0, 1), repeat=len(w)):
            levels[sum(a*b for a, b in zip(w, row))].append(row)
        check(all(levels) and all(len(levels[i]) > 1 for i in range(1, 8)))
        for prev, nxt, dig in product((0, 2, 3, 4), range(2, 5), range(2)):
            if not prev and nxt == 4:
                continue
            check(0 <= dig+2*nxt-prev <= 7)
    print("Reversed sum bit totals and choices at the first two sites verified")
    certificate()


def estimates():
    check(Q == 2**5*3*13*41**2*109961**2 and Q % 7 == 1)
    check(all(prime(p) for p in (41, 109961, 1597)))
    check({pow(2, i, 13) for i in range(12)} == set(range(1, 13)))
    check(272 % 13 == 12 and 33*pow(64, -1, 13) % 13 == 6)
    check(all((8+18*b) % 13 != 0 for b in (0, 2, 12)))
    check(gcd(63*65*23, 17*37*61) == 1)
    check(gcd(27*7*41*109961*1597, 2*5*13*17*19*23*37*61) == 1)
    for a, d in product((F(726, 1000), F(742, 1000)), (0, F(1, Q))):
        def norm(t, y):
            return y*((2-a)*(t+3)+d) + 4*(a*(t+3)-d)
        for t, y in product((F(499, 1000), F(517, 1000)), (F(49, 100), F(53, 100))):
            check(F(986, 1000) < norm(t, y)/norm(F(508, 1000), F(51, 100)) < F(1014, 1000))
            check(F(84, 100) < (t+3)/(a*(t+3)-d)-F(1, 2) < F(89, 100))
    check(F(555, 10)/F(1014, 1000)/F(1002, 1000) > 54)
    check(F(555, 10)/F(986, 1000)/F(998, 1000) < 57)
    check(7*351*2 < 108*100**2)
    print("All fixed guards and rational endpoint bounds verified")


def trees():
    LUCAS.update(CERTS)
    inputs = [pair(reduce(join, [NEUTRAL[1]]*i + [NEUTRAL[0]]*(7-i)
                          + [END, ONE[0]])) for i in range(8)]
    h, v = inputs[3]
    check(gcd(h, v) == 1)
    check(all(inputs[i] == (h - 26*65**6*9*(i-3), v) for i in range(8)))
    right = []
    for j, x in enumerate(TS):
        word = prepare(x + (64 << 24), 31)[0 if j else 2:]
        pair1, pair7 = [apply(row, word)[::2] for _, _, row in (SEEDS[2:] if j else NEW)]
        check(pair7 == tuple(7*q for q in pair1))
        right.append(pair1)
    r, u = right[0]
    check((r, u) == (86750380071, 172837657075))
    check(all(sum(p[i] for p in right[1:]) == 3*right[0][i] for i in (0, 1)))
    print("Left and right before returns", inputs[3], right)
    hits = []
    examples = []

    def fano(p, vals):
        check(sum(vals) == 3*p and {(n-p) % 7 for n in vals} == {1, 2, 4})
        check(all((n-p) % 54 == 0 for n in vals))
        check(sum(7*n for n in vals) == 3*(7*p))

    for key in WORDS:
        w = literal(key)
        sign, b, q = loop(w)
        check(sign == 1 and q == Q**3 and b//2 % 27 == 23)
        ports = []
        for h0, v0 in inputs:
            D = 2*h0 + 6*v0
            H = h0 + 2*v0 + b*D
            a, c = q*D-H, 2*H
            for f in (1, 7):
                # MK cancels the two placeholder registers.
                check(apply((f*h0, 0, f*v0, 0), "MK"+w+"M")[::2] == (f*a, f*c))
            ports.append((a, c))
        a, c = ports[3]
        check(gcd(a, c) == 1 and a % 7 == 1)
        layer = [a*z+2*c*y for z, y in right]
        check(prime(layer[0]))
        fano(layer[0], layer[1:])
        signs = []
        for index, (z, y) in enumerate(right[1:], 1):
            row = [i*z+2*j*y for i, j in ports]
            s = 1 if (row[4]-row[3]) % 7 in (1, 2, 4) else -1
            fano(layer[index], [row[3+s*d] for d in (1, 2, -3)])
            signs.append(s)
        print("Word", key, "prime", layer[0], "signs", signs)
        hits.append(layer[0])
        examples += [explicit(key, j, layer[0]) for j in (0, 1)]
    data = json.dumps(examples, indent=2)+"\n"
    if len(sys.argv) == 2:
        with Path(sys.argv[1]).open("x") as dest:
            dest.write(data)
    else:
        check(Path(__file__).with_suffix(".json").read_text() == data)
    print("Four explicit strong tournaments, orders", [x["order"] for x in examples])
    check(hits[1]-hits[0] == 42*(2*h+6*v)*Q**2*(4*u-r))
    print("Both Lucas certificates, 13 paired nodes per tree, common residue mod 54")


if __name__ == "__main__":
    small()
    estimates()
    test_join()
    trees()
