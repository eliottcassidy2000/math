"""Independent checks at the centered integer. No external packages or generators."""
from array import array
from itertools import combinations, product
from math import gcd

from chan_pak_prescribed_answer import bits, counts, join, read_code, strong


def check(ok, case):
    if not ok:
        raise ValueError(case)


def path_count(out):
    # The C++ code builds small ports by starts. Here count *ends* on the
    # whole joined tournament, without any product formula or path splitting.
    n = len(out)
    check(n <= 18 and all(((out[i] >> j) ^ (out[j] >> i)) & 1
                          for i, j in combinations(range(n), 2)), "arcs")
    pred = [((1 << n)-1) ^ x ^ (1 << i) for i, x in enumerate(out)]
    ends = [array('Q', [0])*(1 << n) for _ in out]  # 18! fits
    for s in range(1, 1 << n):
        for j in bits(s):
            sub = s ^ (1 << j)
            total = int(not sub)
            for i in bits(sub & pred[j]):
                total += ends[i][sub]
            ends[j][s] = total
    return sum(row[-1] for row in ends)


def examples():
    library = {(1, 1): ([0], 0)}
    for n, h, u, k, i, code in [
        (7, 73, 77, 1028, 4, "111101110111111111101"),
        (9, 509, 540, 12940, 8, "110110011111101111111111111111111110"),
        (8, 415, 456, 6184, 6, "1101010111101111011111111110"),
        (9, 445, 894, 11684, 3, "111011111111111111000111011111111101"),
        (9, 2203, 6673, 36632, 2, "110110011111000111111101011111110110"),
    ]:
        check(len(code) == n*(n-1)//2, code)
        out = read_code(n, code)
        H, K, U = counts(out)
        check((H, K, U[i]) == (h, k, u) and gcd(h, k) == gcd(h, u) == 1
              and strong(out), code)
        library[h, u] = (out, i)
    for p, h, u, b, v, B, V in [
        (227, 1, 1, 73, 77, 509, 540),
        (1000003, 415, 456, 445, 894, 2203, 6673),
    ]:
        check((V-7*v, 7*b-B, b*V-B*v) == (h, 2*u, p), "unit step")
        for target, x, y in [(p, b, v), (7*p, B, V)]:
            out = join(library[h, u], library[x, y])
            actual = path_count(out)
            check(strong(out) and actual == target, target)
            print("direct count", len(out), actual)


def local_tests():
    for a, b, c, d in product(range(2), repeat=4):
        check(2*(a*d+b*c) == 2*(a*d-b*c)**2+4*a*b*c*d, "wedge")
    for l, A, B, C in zip([2, 3, 5, 7, 11, 13, 17, 19],
                          [0, 2, 18, 60, 270, 462, 1080, 1530],
                          [0, 2, 30, 120, 630, 1122, 2760, 3978],
                          [0, 1, 12, 45, 225, 396, 960, 1377]):
        r = range(1, l)
        limit = (l-1)*(l-2)
        check(sum(x**3//l for x in r) == A, ("cube", l))
        check(sum(x**3 < l*j for x in r for j in range(1, limit+1)) == B,
              ("inverse", l))
        check(sum(i*j//l for i in r for j in r) == C, ("product", l))
        if l == 2:
            continue
        t = (l-1)//2
        check(A+B == 4*C and C-A//2 == (l-2)*t*(t-1)//2, ("split", l))
        for N in (0, 1):
            total = units = left = 0
            grid = set()
            for h, x, b, v in product(range(l), repeat=4):
                if not ((h or x) and (b or v)) or (h*b+x*v-N) % l:
                    continue
                total += 1
                if h*x*b*v:
                    units += 1
                    if N:
                        j = (l-1)*((h*b-1) % l-1)+x
                        grid.add((h, j))
                        left += int(h**3 > l*j)
            check(total == (l*l-1)*(l if N else l-1), ("primitive", l))
            check(units == (l-1)**2*(l-1-N), ("all units", l))
            if N:
                check(left == A and len(grid) == units and
                      all(1 <= j <= limit for _, j in grid), ("grid", l))
    L = 2**5 * 3**7 * 5**3 * 7**4 * 11 * 13**2
    check(L == 2184 * 572 * 315**3 and 2184 == 13*(13**2-1), "orders")
    print("wedge, floor sums, primitive matrices, order quotient OK")


def projective_masks():
    # PSL(2,7) on the line with infinity coded by 7.
    actions = set()
    for a, b, c, d in product(range(7), repeat=4):
        if (a*d-b*c) % 7 != 1:
            continue
        row = []
        for x in range(8):
            y, z = (a, c) if x == 7 else (a*x+b, c*x+d)
            row.append(y*pow(z, -1, 7) % 7 if z % 7 else 7)
        actions.add(tuple(row))
    check(len(actions) == 168 and len({p[:2] for p in actions}) == 56,
          "projective action")
    sides = {frozenset(p[i] for i in (7, 1, 2, 4)) for p in actions}
    check(len(sides) == 14 and all(set(range(8))-s in sides for s in sides),
          "complementary sides")
    masks = [tuple(1 if i in s else -1 for i in range(8)) for s in sides if 7 in s]
    for i, j in product(range(8), repeat=2):
        check(sum(s[i]*s[j] for s in masks) == (7 if i == j else -1),
              "balanced resolution")
    return masks


def energy(masks, cells):
    return sum(min(0, sum(value*s[k//8]*s[k % 8] for k, value in enumerate(cells)))**2
               for s in masks)


def comparison_counts(lines):
    masks = projective_masks()
    check(energy(masks, [1]*64) == 0, "uniform")
    check(energy(masks, [int(i//8 != i % 8) for i in range(64)]) == 7*64,
          "punctured uniform")
    for n, expected, center in [
        (1000003, (150645, 5000, 25), 36),
        (7000021, (140035, 22820, 36), 74),
        (1956653, (63900, 9452, 0), 54),
        (13696571, (184628, 3330, 696), 91),
    ]:
        totals = []
        for a in expected:
            label, *cells = map(int, next(lines).split())
            w = sum(cells)
            check(n == label and len(cells) == 64 and min(cells) >= 0, n)
            check(not totals or w == survivors, ("transition", n))
            totals.append(w)
            check(energy(masks, cells) == a and 252*a <= w*w, ("cut", n))
            survivors = sum(cells[::9])
        lower = (125*totals[0]+48**3-1)//48**3
        check(survivors == center and center >= lower, ("central", n))
        print(n, totals, expected, "certified", lower, "actual", center)
    check(not any(line.strip() for line in lines), "unexpected table")


if __name__ == "__main__":
    import sys
    if sys.argv[1:] == ["--comparisons"]:
        comparison_counts(iter(sys.stdin))
    else:
        check(len(sys.argv) == 1, "usage: supply no options or --comparisons")
        local_tests()
        examples()
