"""Exact certificates for the two Zeckendorf notes. Python 3.10+, no dependencies."""
from collections import Counter
from itertools import combinations, permutations, product
from math import comb, gcd


def check(ok):
    if not ok:
        raise ArithmeticError("certificate mismatch")


def transpose(A):
    return list(map(list, zip(*A)))


def mm(A, B):
    cols = transpose(B)
    return [[sum(x*y for x, y in zip(row, col, strict=True)) for col in cols] for row in A]


def det(A):
    """Fraction-free elimination, with row exchanges."""
    n = len(A)
    check(all(len(r) == n for r in A))
    a = [list(row) for row in A]
    sign = last = 1
    for i in range(n):
        t = next((j for j in range(i, n) if a[j][i]), None)
        if t is None:
            return 0
        if t != i:
            a[i], a[t] = a[t], a[i]
            sign *= -1
        z = a[i][i]
        for j in range(i+1, n):
            r, s, b = a[j], a[i], a[j][i]
            for k in range(i+1, n):
                r[k], rem = divmod(r[k]*z - b*s[k], last)
                check(not rem)
        last = z
    return sign*last


def basis(A, p):
    """Indices of the first linearly independent rows over F_p."""
    rows, indices = {}, []
    for i, row in enumerate(A):
        v = [x % p for x in row]
        for j in range(len(v)):
            c = v[j]
            if not c:
                continue
            if j not in rows:
                rows[j] = [x * pow(c, -1, p) % p for x in v]
                indices.append(i)
                break
            v = [(x-c*y) % p for x, y in zip(v, rows[j])]
    return indices


def rank(A, p):
    return len(basis(A, p))


def arithmetic():
    fibers = {}
    for a, b in combinations(range(2, 41), 2):
        if gcd(a, b) != 1:
            continue
        S, P = a+b, a*b
        live = {a, b}
        for n in range(S, P+1):
            if any(n-i in live and i < n-i for i in live):
                live.add(n)
        holes = sorted(set(range(1, P+1))-live)
        h, q = len(holes), sum(holes)
        check(2*h == P+S-5 and holes[-1] == P)
        check(12*q == (P+S)*(2*P+S) + P-12*S-1)
        fibers.setdefault(h, []).append((a, b, q))
        if a == 2:
            check(holes == sorted([*range(1, b, 2), *range(4, 2*b+1, 2)]))
    first = min(h for h, v in fibers.items() if len(v) >= 2)
    check(first == 9 and fibers[9] == [(2, 7, 63), (3, 5, 66)])
    print("First repeated hole count, seeds and first moments:", first, fibers[9])
    for h in range(2, 13):
        z = [i for i in range(1 << h) if not (i & (i >> 1))]
        counts = Counter(i.bit_count() for i in z)
        check(counts == {k: comb(h+1-k, k) for k in range((h+1)//2+1)})
    D = [0, 1, 2, 4, 5, 3, 6, 7]
    H = [[(-1)**((i & j).bit_count()) for j in D] for i in D]
    vals = [det([r[:n] for r in H[:n]]) for n in (3, 5, 8)]
    check(vals == [4, -32, 4096])
    print("Walsh corner determinants:", vals)


def mul(A, B):
    C = Counter()
    for (i, j), u in A.items():
        for (k, l), v in B.items():
            C[i+k, j+l] += u*v
    return {t: v for t, v in C.items() if v}


delta = mul({(1, 0): 1, (0, 0): -1}, {(0, 1): 1, (0, 0): -1})
G = mul(delta, mul({(1, 0): 1, (0, 1): -1}, {(1, 1): 1, (0, 0): -1}))
L = mul(G, delta)
digits = range(8)
square = list(product(digits, repeat=2))
offsets = list(product(range(5), repeat=2))
rim = [i for i, (a, b) in enumerate(offsets) if not a*b]


def translates(mask, side, cells):
    shifts = list(product(range(side), repeat=2))
    return [[mask.get((i-a, j-b), 0) for a, b in shifts] for i, j in cells]


def flags():
    """Projective point 7 is infinity. Derive inner triples two ways."""
    group = set()
    for a, b, c, d in product(range(7), repeat=4):
        if (a*d-b*c) % 7 != 1:
            continue
        def image(x):
            u, v = (a, c) if x == 7 else (a*x+b, c*x+d)
            return u*pow(v, -1, 7) % 7 if v % 7 else 7
        group.add(tuple(map(image, digits)))
    Z = tuple(i for i in digits if not (i & (i >> 1)))
    flags = Counter((tuple(sorted(g[i] for i in Z)), tuple(sorted(g[i] for i in Z[:3])))
                    for g in group)
    check(len(group) == 168 and len(flags) == 56 and set(flags.values()) == {3})
    for S, U in flags:
        stab = [g for g in group if tuple(sorted(g[i] for i in S)) == S]
        check(len(stab) == 3 and all(tuple(i for i in S if g[i] != i) == U
                                      for g in stab if g != tuple(digits)))
    return sorted(flags)


def frame(s):
    return tuple(tuple(map(int, part)) for part in s.split())


def middle(k):
    S, U, T, V = k
    return [(i, j) for i in S for j in T if i not in U or j not in V]


def matrices(k):
    cells = middle(k)
    return translates(G, 5, cells), translates(L, 4, cells)


# Order is lexicographic on the 16 cells of each middle region.
certificates = {
    frame("12456 456 01267 267"): [
        [-4,-6,-3,3,6,-2,-3,0,0,3,2,0,1,0,0,0],
        [2,4,2,-2,-4,1,2,0,0,-2,-1,0,0,0,1,0],
        [11,14,8,-8,-16,4,7,0,0,-8,-4,1,0,2,0,3]],
    frame("01237 037 12356 123"): [
        [-5,0,0,0,0,-2,-1,-1,0,1,-1,2,-2,0,2,0],
        [0,-5,-1,0,1,-1,-2,0,0,0,-2,-4,0,-2,0,2]],
    frame("12345 135 01237 037"): [
        [12,-12,0,-11,-18,-7,7,0,-9,6,5,0,1,-1,6,0],
        [-4,4,-6,-1,2,-1,1,0,2,0,0,2,0,0,0,1]],
    frame("12346 236 01367 013"): [
        [0,0,0,-4,-3,-3,-6,-2,-4,0,0,0,-1,-2,1,0],
        [0,0,0,0,-4,0,-3,0,-2,0,0,0,0,-1,0,1]],
}


def census():
    check({(i, j) for (i, j), t in L.items() if t % 2}
          == {(i, j) for i, j in product(range(5), repeat=2)
              if sorted([abs(i-2), abs(j-2)]) == [1, 2]})
    lines = []
    for f in (lambda i,j:i, lambda i,j:j, lambda i,j:i+j, lambda i,j:i-j):
        for c in sorted({f(*x) for x in square}):
            lines.append([int(f(*x) == c) for x in square])
    allg = translates(G, 5, square)
    check(rank(lines, 2) == 39 and rank(allg, 2) == 25)
    check(not any(map(any, mm(lines, allg))))
    F = flags()
    good, odd, losses, rich = {}, Counter(), Counter(), []
    same = Counter()
    for (S, U), (T, V) in product(F, repeat=2):
        M = translates(G, 5, product(S, T))
        r = rank(M, 2)
        if S == T:
            same[r] += 1
        if r < 25:
            continue
        k = S, U, T, V
        d = det(M)
        E, D = matrices(k)
        e = det(D)
        good[k] = d, e
        if e % 2:
            check(abs(d) == 1)
            odd[abs(e), rank(D, 3), rank(D, 7), rank(D, 29)] += 1
        loss = len(annihilator(D)) if not e else 0
        losses[loss] += 1
        if loss == 3:
            rich.append(k)
    check(len(good) == 224 and same == {16:4, 18:18, 20:34})
    check(odd == {(147,15,15,16):4, (783,14,16,15):4})
    check(losses == {0:40, 1:116, 2:64, 3:4})
    # Direct ranks for the upper bound on local readouts. These four have
    # 3-dimensional local annihilators over Q by the exact elimination below.
    print("Identical axes, binary ranks:", sorted(same.items()))
    print("Line-admissible:", len(good), "out of", len(F)**2)
    print("Odd |det|, ranks at 3,7,29, frequency:", sorted(odd.items()))
    print("Local dimensions over Q:", sorted(losses.items()))
    return good, rich


def annihilator(D):
    """Rational basis for the left kernel, valid for rectangular D."""
    m, n = len(D), len(D[0])
    from fractions import Fraction
    A = [list(map(Fraction, r)) for r in transpose(D)]
    piv = []
    for j in range(m):
        i = len(piv)
        k = next((a for a in range(i, n) if A[a][j]), None)
        if k is None:
            continue
        A[i], A[k] = A[k], A[i]
        A[i] = [v/A[i][j] for v in A[i]]
        for a in range(n):
            if a != i and A[a][j]:
                A[a] = [v-A[a][j]*w for v, w in zip(A[a], A[i])]
        piv.append(j)
    return [[-A[piv.index(t)][j] if t in piv else int(t == j) for t in range(m)]
            for j in range(m) if j not in piv]


def recovery(good, rich):
    from math import lcm
    large = []
    for k in rich:
        E, D = matrices(k)
        A = annihilator(D)
        check(len(A) == 3 and not any(map(any, mm(A, D))))
        for row in mm(A, E):
            factor = lcm(*(x.denominator for x in row))
            large.append([int(factor*x) for x in row])
    check(len(large) - len(annihilator(large)) == 6)
    rows, pooled = [], []
    for i, (k, A) in enumerate(certificates.items()):
        check(k in good)
        E, D = matrices(k)
        check(not any(map(any, mm(A, D))))
        rows.extend([[r[j] for j in rim] for r in mm(A, E)])
        if i >= 2:
            pooled.extend(E)
    selected = basis(pooled, 2)
    check(len(selected) == 25 and abs(det([pooled[i] for i in selected])) == 1)
    check(abs(det(rows)) == 1)
    print("Four largest local spaces together have rank 6 over Q")
    print("Four local frames, determinant:", det(rows))
    print("Pooled frames 3 and 4, unimodular row indices:", selected)


def sign(r, x):
    return (-1)**((r & x).bit_count())


def cuts(phi, mask, side):
    # Columns correspond to every translate, including diagonal translates.
    rows = []
    for r in range(1, 8):
        s = [sign(r, x) for x in phi]
        vals = []
        for a, b in product(range(side), repeat=2):
            w = sum(v*s[i+a]*s[j+b] for (i, j), v in mask.items())
            check(w % 4 == 0)
            vals.append(w//4)
        rows.append(vals)
    check(not any(map(sum, transpose(rows))))
    return rows


def wedge(phi):
    rows = []
    for r in range(1, 8):
        s = [sign(r, x) for x in phi]
        d = [(s[i]-2*s[i+1]+s[i+2])//2 for i in range(6)]
        u = [d[i]+d[i+2] for i in range(4)]
        v = d[1:5]
        rows.append([u[i]*v[j]-v[i]*u[j] for i, j in product(range(4), repeat=2)])
    check(rows == cuts(phi, L, 4))
    return [[row[4*i+j] for i, j in combinations(range(4), 2)] for row in rows[:6]]


def fano(good):
    phi = (7,6,4,1,2,5,3,0)
    W = wedge(phi)
    A = cuts(phi, G, 5)[:6]
    shifts = [(0,1),(0,2),(1,2),(1,4),(2,4),(3,4)]
    check(abs(det([[r[5*i+j] for i,j in shifts] for r in A])) == 1)
    v, q = [0,-21,12,-12,-2,-17], [0,17,-14,24,-13]
    check(abs(det(W)) == 49 and not any(x % 49 for x in mm([v], W)[0]))
    check([x % 49 for x in mm([v], A)[0]] == [(q[j]-q[i]) % 49 for i,j in offsets])
    profiles = []
    rotated = offsets[:]
    for _ in range(4):
        profiles.append([q[j]-q[i] for i,j in rotated])
        rotated = [(j,4-i) for i,j in rotated]
    check(rank(profiles, 7) == 3 and rank(profiles[::2], 7) == 2)
    counts, cyclic, index49 = Counter(), set(), set()
    for perm in permutations(range(3,8)):
        if next(x for x in perm if x >= 4) != 4:
            continue
        f = (1,2)+perm+(0,)
        z = abs(det(wedge(f)))
        counts[z] += 1
        rot = dict(zip(f, f[1:7]+f[:1]+(0,)))
        linear = all(rot[i^j] == rot[i]^rot[j] for i,j in square)
        if linear:
            cyclic.add((f, z))
        if z == 49:
            index49.add(f)
    check(counts == {0:18, 15:2, 30:2, 49:2, 57:2, 66:2, 121:2})
    check(cyclic == {((1,2,4,3,6,7,5,0),49), ((1,2,4,5,7,3,6,0),121)})
    check(index49 == {(1,2,4,3,6,7,5,0), (1,2,4,5,6,3,7,0)})
    # The two Z/49 tests have distinct reductions mod seven.
    projected = []
    for k, (d, e) in good.items():
        if abs(e) != 147:
            continue
        E, D = matrices(k)
        # Any nonzero row of adj(D) mod 7 yields the obstruction.
        for j in range(16):
            c = [(-1)**(i+j)*det([r[:j]+r[j+1:] for r in D[:i]+D[i+1:]])
                 for i in range(16)]
            if any(x % 7 for x in c):
                projected.extend(mm([c], E))
                break
    check(len(projected) == 4 and rank(projected, 7) == 3
          and rank(projected+profiles, 7) == 6)
    print("Two families of mod-seven tests, ranks 3 + 3 = 6")
    print("Six cut determinant, rotation rank:", det(W), rank(profiles,7))
    print("All normalized labelings:", sorted(counts.items()))


def factorizations(N):
    factors = [{} for _ in range(N+1)]
    for p in range(2, N+1):
        if factors[p]:
            continue
        for j in range(p, N+1, p):
            x = j
            while x % p == 0:
                x //= p
                factors[j][p] = factors[j].get(p, 0) + 1
    return factors


def observations():
    cutoff = 420**2
    factors = factorizations(cutoff+7)
    exceptional = {}
    for m in range(1, cutoff+1):
        smooth = [v for v in factors[m:m+8] if max(v, default=1) <= 7]
        if len(smooth) > 1:
            vectors = [[1]+[v.get(p, 0) for p in (2,3,5,7)] for v in smooth]
            nullity = len(annihilator(vectors))
            if nullity:
                exceptional[m] = nullity
    check(exceptional == {1:3,2:3,3:3,4:2,5:2,6:1,7:1,8:1,9:1,14:1})
    print("Affine dependencies, start and dimension:", sorted(exceptional.items()))

    def rows(m):
        values = factors[m:m+8]
        return [[v.get(p, 0) for v in values] for p in sorted(set().union(*values))]

    def observation(m, n):
        test = [[a[i]*b[j] for i,j in square] for a in rows(m) for b in rows(n)]
        return mm(test, translates(G, 5, square))

    def null(A):
        return annihilator(transpose(A))

    ranks = {m: 25-len(null(observation(m,m))) for m in exceptional}
    check(list(ranks.values()) == [15,16,16,20,20,25,25,25,25,25])
    print("Equal starts, rank on ghosts:", sorted(ranks.items()))
    chain = []
    for m, n in [(2,9), (3,3), (5,0)]:
        chain.extend(observation(m,m))
        ker = null(chain)
        check(len(ker) == n)
        check(all(row[5*i+j] == row[5*j+i] for row in ker for i,j in offsets))
    # A unit gcd of full minors certifies an integral left inverse.
    d = 0
    for p in (2, 3, 5, 7, 11, 13, 29):
        choice = basis(chain, p)
        if len(choice) == 25:
            d = gcd(d, det([chain[i] for i in choice]))
    check(d == 1)
    check(abs(det(observation(4,5))) == 1)
    print("Fibonacci increments 16,6,3, gcd 1. Mixed (4,5) determinant:", det(observation(4,5)))
    def prime_rows(m, primes=(2,3,5)):
        return [[factors[m+i].get(p, 0) for i in digits] for p in primes]

    U = prime_rows(2, (2,3,5,7))
    small = prime_rows(2)
    first = observation(2,2)
    check(rank(first, 2) == 14)
    W = [[1]*8] + U + prime_rows(5)
    check(det(W) == -1)
    T = [[0,0,-14,-32,-9,11,7,0],
         [-2,1,-3,-5,-3,3,2,2],
         [0,0,0,0,0,0,0,1]]
    check(mm(T, W) == prime_rows(15))
    amplitudes = {}
    for n in (2,3,5,6,8,15,18,36):
        B = prime_rows(n)
        d = det([[1]*8]+U+B)
        mixed = mm([[r[i]*s[j] for i,j in square] for r in small for s in B],
                   translates(G, 5, square))
        check(det(first+mixed) == -4*d**3)
        if n == 5:
            check(rank(first+mixed, 2) == 23)
        amplitudes[n] = d
    check(amplitudes == {2:0,3:-11,5:-1,6:-4,8:-8,15:-1,18:0,36:-5})
    print("One-axis determinants:", sorted(amplitudes.items()))
    print("Start 5, mixed square determinant 4 and rank mod two 23")
    for h in range(1, 13):
        marked = set()
        for i in range(1 << h):
            w = list(format(i, "0%db" % h))
            tags = []
            j = h-1
            while j > 0:
                if w[j] == "1":
                    tags.append(w[j-1])
                    w[j-1] = "0"
                    j -= 2
                else:
                    j -= 1
            check("11" not in "".join(w) and len(tags) == w[1:].count("1"))
            marked.add(("".join(w), "".join(tags)))
        check(len(marked) == 1 << h)
    print("Marked words verified through depth 12")


if __name__ == '__main__':
    arithmetic()
    observations()
    admissible, largest = census()
    recovery(admissible, largest)
    fano(admissible)
