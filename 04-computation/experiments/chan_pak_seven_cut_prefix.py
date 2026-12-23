"""Original seven-cut test on the full small boxes. Run with python3 -B and nauty."""
from collections import Counter
from functools import lru_cache
from itertools import product
from math import factorial, gcd
from subprocess import check_output

from chan_pak_centered_comparison import check, projective_masks
from chan_pak_independent_questions import covers, word_value
from chan_pak_prescribed_answer import counts, read_code, strong
from chan_pak_prescribed_partner_density import binary, height, prime

PHI = (7, 6, 4, 1, 2, 5, 3, 0)
MASKS = projective_masks()


def left_library():
    # Strong orders >=8 have >=45 paths by the order-eight check,
    # strong deletion and path insertion. At h=45, 3 divides G.
    ports = set()
    for n in range(3, 9):
        boards = check_output(["gentourng", "-cq", str(n)], text=True).split()
        minimum = 1 << 30
        for code in boards:
            a = read_code(n, code)
            check(strong(a), "strength")
            h, f, values = counts(a)
            minimum = min(minimum, h)
            if n == 8 or h > 46:
                continue
            cover = covers(tuple(a))
            check(cover[1] == h and 2*h+cover[2] == f, "slot counts")
            G = gcd(*(factorial(j-1)*x for j, x in enumerate(cover) if j))
            if G == 1:
                for u in values:
                    if 8*u <= 10*h <= 9*u and gcd(h, u) == 1:
                        ports.add((h, u))
        if n == 8:
            check(len(boards) == 6008 and minimum == 45, (n, len(boards), minimum))
    return sorted(ports)


@lru_cache(maxsize=400000)
def right(v):
    w = binary(v)
    check(w[0] == 1 and w[-1] == 0, "endpoints")
    b = word_value(w, 1, 2*v)
    check(b == height(w) and 0 < b <= v and b % 2, "one-apex formula")
    for p in range(3, len(w)+2, 2):
        if prime(p) and b % p == 0:
            if not any(word_value(w, z, p) for z in range(2, (p+1)//2)):
                return None
    return b


def triples(ports, n, d, brute=False):
    # alpha=1/d. Here D=1 and the real error bound is automatic.
    check(d in (4, 5) and n**(d-3) < 2**(16*d) and
          n*9**d < 470**d, "size or dyadic level")
    for h, u in ports:
        if not u**d <= n <= (2*u)**d:
            continue
        m = 8*u+3*h
        lo, hi = (4*n+m-1)//m, 201*n//(50*m)
        if brute:
            sites = range(lo | 1, hi+1, 2)
        else:
            v = lo+(n*pow(2*u, -1, h)-lo) % h
            sites = range(v if v % 2 else v+h, hi+1, 2*h)
        for v in sites:
            c, r = divmod(n-2*u*v, h)
            if r or gcd(c, v) != 1:
                continue
            check(0 < c <= v and c % 2 and h < 2*v and
                  v**d <= n**(d-1), "interval")
            b = right(v)
            if b is not None:
                yield h, u, v, b, c


def pascal(x):
    return x ^ (6 if x & 1 else 0)


def walsh(a, x):
    return 1-2*((a & x).bit_count() % 2)


def verify_level(pairs):
    mu = Counter(PHI[i] ^ PHI[j] for i, j in pairs)
    signs = [sum(s[i]*s[j] for i, j in pairs) for s in MASKS]
    tree = []
    branch = []
    for r in range(3):
        d = [sum(walsh(1 << r, x)*k for x, k in mu.items()
                 if x % (1 << r) == a) for a in range(1 << r)]
        branch.append(d[0])
        tree.extend(sum(walsh(b, a)*v for a, v in enumerate(d)) for b in range(1 << r))
    relabeled = [sum(walsh(a, pascal(x))*v for x, v in mu.items()) for a in range(1, 8)]
    check(sorted(tree) == sorted(signs) == sorted(relabeled), "tree/projective")
    w, z = len(pairs), sum(i == j for i, j in pairs)
    q = sum(min(0, x)**2 for x in signs)
    revenue = sum((1 << r)*x for r, x in enumerate(branch))
    cost = sum((1 << r)*max(0, -x) for r, x in enumerate(branch))
    check(w+revenue == 8*z and cost**2 <= 7*q, "branch")
    if w == 37 and z == 6:
        check(branch == [-3, 3, 2] and 6*cost <= w, "repair")
    check(8*z == w+sum(signs) and z == mu[0], "trace")
    check(252*q > w*w or 48*z >= 5*w, "inequality")
    return w, z, q


def compare(n, d, rows):
    alive = rows
    t = 0
    while 8**(t*d) <= n**(d-1):
        t += 1
    report = []
    for s in range(t):
        m = 8**s
        pairs = [((b//2//m) % 8, (c//2//m) % 8) for _, _, _, b, c in alive]
        result = verify_level(pairs)
        alive = [r for r in alive if (r[-2]-r[-1]) % (16*m) == 0]
        check(result[1] == len(alive), "survivor")
        report.append(result)
    check(alive == [r for r in rows if r[-1] == r[-2]], "final")
    check(len({r[2] for r in alive}) == len(alive), "injective reading")
    return report, alive


def controls():
    check(sum((8 >> r)*(1+(1 << r) if r else 1) for r in range(4)) == 39, 39)
    check(all(pascal(pascal(i)) == i for i in range(8)), "Rule 90 boundary")
    check(set(MASKS) == {tuple(walsh(a, x) for x in PHI) for a in range(1, 8)},
          "Fano chart")
    hostile = [(0, i) for i in range(1, 8)]*3+[(0, 0)]*4+[(0, 1), (2, 5)]
    check(verify_level(hostile) == (27, 4, 4), "raw")
    check(verify_level([(pascal(i), pascal(j)) for i, j in hostile]) == (27, 4, 2),
          "raw relabel")
    check(verify_level(list(product(range(8), repeat=2))) == (64, 8, 0), "uniform")
    for r in range(1, 5):
        t = 2*r
        R = 1 << r
        good = sum((x-y)*(a-b) % (1 << t) == 0
                   for x, y, a, b in product(range(R), repeat=4))
        check(good == 2*R**3-R**2, ("moment", r))
        for i, j in product(range(t), repeat=2):
            check(2**(t+1+j-i-2) == 2**(t-1-i)*2**j, "run coefficient")


def run():
    controls()
    ports = left_library()
    print("primitive content-one slope ports through height 46", len(ports))
    for d, p, a, expected in [
        (4, 1000003, 1, [(8, 0, 96)]),
        (4, 1000003, 7, [(47, 6, 171), (6, 0, 28)]),
        (4, 5024177, 1, [(37, 6, 44), (6, 2, 0), (2, 2, 0), (2, 1, 0)]),
        (5, 29999989, 7, [(1389, 173, 1700), (173, 26, 75), (26, 2, 156), (2, 0, 8)]),
    ]:
        n = p*a
        check(prime(p), p)
        rows = list(triples(ports, n, d))
        check(rows == list(triples(ports, n, d, True)), ("progression", n))
        report, hits = compare(n, d, rows)
        print(n, d, report, "exact", hits)
        check(report[:len(expected)] == expected, n)
        check(all(z == w == len(hits) and q == 0
                  for w, z, q in report[len(expected):]), "end")
    print("all checks passed")


if __name__ == "__main__":
    run()
