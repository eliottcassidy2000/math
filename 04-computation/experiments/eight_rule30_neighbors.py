"""Independent finite controls for neighboring cuts. No external dependencies."""
from itertools import combinations, permutations


def check(statement):
    if not statement:
        raise AssertionError()


def coordinates(words):
    # Return coefficients in one row basis, using a stream of echelon vectors.
    echelon = {}
    result = []
    for word in words:
        code = 0
        while word:
            pivot = word.bit_length()
            if pivot not in echelon:
                echelon[pivot] = (word, 1 << len(echelon))
            residual, bit = echelon[pivot]
            word ^= residual
            code ^= bit
        result.append(code)
    return result, len(echelon)


def pmul(a, b):
    # Binary polynomials, low coefficient first.
    p = 0
    while b:
        p ^= a << ((b & -b).bit_length()-1)
        b &= b-1
    return p


def minor(rows, cols):
    result = 0
    for perm in permutations(cols):
        term = 1
        for w, j in zip(rows, perm):
            term = pmul(term, w[j])
        result ^= term
    return result


def select(rows):
    # Search every size in descending order, no rational row reduction.
    width = len(rows[0])
    for d in range(min(len(rows), width), -1, -1):
        for rs in combinations(rows, d):
            for cs in combinations(range(width), d):
                delta = minor(rs, cs)
                if delta:
                    return rs, cs, delta
    raise AssertionError()


def matrix(a, b, r, t):
    rows, projections = [], []
    for m, (x, y) in enumerate(zip(a, b), 1):
        alpha = tuple((x >> i) & 1 for i in range(r))
        beta = tuple((y >> i) & 1 for i in range(t))
        rows.append(tuple(z << m for z in alpha) + beta)
        projections.append(alpha + (0,)*t)
    basis, cols, delta = select(rows)
    bad = set()
    for m, projection in enumerate(projections, 1):
        if any(minor(basis + (projection,), cols + (c,))
               for c in range(r+t) if c not in cols):
            bad.add(m)
    for n in range(1, len(bad)+1):
        for indices in combinations(sorted(bad), n):
            if all(x > sum(indices[:j]) for j, x in enumerate(indices)):
                check(n <= r+t-1)
    return bad, delta


def order(delta):
    g = delta >> ((delta & -delta).bit_length()-1)
    if g == 1:
        return 1
    z = 1
    for q in range(1, 1 << (g.bit_length()-1)):
        z <<= 1
        if z >= (1 << (g.bit_length()-1)):
            z ^= g
        if z == 1:
            return q
    raise AssertionError()


def block(word, start, width):
    return (word >> start) & ((1 << width)-1)


def flat(words, start, width):
    return sum(block(x, start, width) << (width*j) for j, x in enumerate(words))


def audit(words, k, s, M, physical=False):
    D = M*M
    check(k >= s*(2*D + 2**D))
    ranks = []
    bases = []
    for w in (k, k+s):
        _, R = coordinates([flat(words, m*w, w) for m in range(1, M+2)])
        ranks.append(R)
        bases.append(coordinates([flat(words, m*w, 2*k) for m in range(1, M+1)]))
        check(bases[-1][1] <= 2*R)
    (a, r), (b, t) = bases
    bad, delta = matrix(a, b, r, t)
    p = s*order(delta)
    check(delta.bit_length() <= D+1 and p <= s*2**D)
    for m in range(1, M+1):
        if m in bad:
            continue
        for x in words:
            recurrence = 0
            for j in range(D+1):
                if (delta >> j) & 1:
                    recurrence ^= block(x, m*k+j*s, 2*k-s*D)
            check(recurrence == 0)
            start = m*k+s*D
            check(block(x, start, k) == block(x, start+p, k))
    if physical:
        z, count = 1, 0
        while 2*z <= M:
            check(any(i in bad for i in range(z, 2*z+1)))
            z *= 3
            count += 1
        check(2*sum(ranks) >= count+1)
    return sorted(bad), delta, p, ranks


def traces(N):
    row, traces = 1, [0]*7
    for i in range(N):
        for j in range(-3, 4):
            if i+j >= 0 and (row >> (i+j)) & 1:
                traces[j+3] |= 1 << i
        row = (row << 2) ^ ((row << 1) | row)
    # Independent scalar replay of the initial signed-site pattern.
    cells = {0}
    for n in range(100):
        for x in range(-3, 4):
            check(((traces[x+3] >> n) & 1) == (x in cells))
        cells = {x for x in range(-n-1, n+2)
                 if (x-1 in cells) ^ ((x in cells) or (x+1 in cells))}
    return traces


def main():
    # Degree-difference cycles disprove an unrestricted r+t-1 bound.
    bad, _ = matrix([1, 1, 2, 2], [2, 1, 2, 1], 2, 2)
    check(bad == {1, 2, 3, 4})
    print("cycle control", sorted(bad))
    for M, k, s in ((2, 32, 1), (3, 1100, 2), (4, 66000, 1)):
        n = (M+2)*(k+s)
        periodic = ((1 << (3*((n+2)//3)))-1)//7
        for label, word in (("zero", 0), ("one", (1 << n)-1),
                            ("third", periodic), ("defect", periodic ^ (1 << (2*k+17))),
                            ("pulse", 1 << (2*k+17))):
            result = audit([word], k, s, M)
            print("synthetic", M, label, result)
        check(not audit([0], k, s, M)[0])
        check(audit([1 << (2*k+17)], k, s, M)[0] == [1, 2])
        if M == 4:
            check(audit([periodic], k, s, M)[:3] == ([], 18, 3))
    thue_morse = sum((bin(i).count("1") % 2) << i for i in range(8192))
    for w in (2**j for j in range(1, 10)):
        check(coordinates([block(thue_morse, m*w, w) for m in range(1, 16)])[1] == 2)
    u = traces(7000)
    tests = 0
    for M, k, s in ((2, 32, 1), (3, 600, 1), (3, 1100, 2)):
        for pair in ((u[3], u[4]), (u[3], u[3] | u[4])):
            print("seed", M, k, s, audit(pair, k, s, M, True))
    # Direct verification of the separated-site lag deadline.
    for i, j in combinations(range(7), 2):
        for U in (4, 10, 31, 63, 100):
            for p in range(1, 51):
                length = U+i-3+(1 << (j-i))*p+1
                check(U+p+length <= 7000)
                check(any(block(u[z], U, length) != block(u[z], U+p, length)
                          for z in (i, j)))
                tests += 1
    print("separated deadlines", tests)


if __name__ == "__main__":
    main()
