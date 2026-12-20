"""Height-valued Nim pairing. Count square chips on the ring, including 0."""
from math import gcd, prod
from fermat_phase_corrections import FACTORS, check, certify


def poly_product(f, g):
    h = 0
    while f:
        h ^= g << ((f & -f).bit_length()-1)
        f &= f-1
    return h


def check_mod(factors):
    m = prod(p**e for p, e in factors.items())
    for p in factors:
        certify(p)
        check(p%8==1)
    signs = {x:sum((pow(x, (p-1)//2, p)==p-1)<<i
                   for i, p in enumerate(factors))
             for x in range(1, m) if gcd(x, m)==1}
    r = len(factors)
    labels = [next(x for x in signs if signs[x]==i) for i in range(1 << r)]
    check(sum(e for i, e in enumerate(factors.values()) if signs[3]>>i & 1)%2==1)
    labels[signs[3]] = 3

    # Choose a height flip around each doubling cycle. At Fermat
    # lengths use the actual carry height h(r)=popcount(r-1) mod 2.
    actual = m in (257, 65537)
    roots = [0]*m
    for j in range(m):
        roots[j*j % m] += 1
    seen, h = bytearray(m), bytearray(m)
    reps = []
    for j in range(1, m):
        if seen[j]:
            continue
        reps.append(j)
        x = j
        while not seen[x]:
            seen[x] = 1
            h[x] = ((x-1).bit_count()%2 if actual else
                    (0 if x==j else 1-h[prev]))
            prev, x = x, 2*x % m
        check(x==j and h[prev]!=h[j])
    for x in range(1, m):
        check(h[x]!=h[2*x % m])
    # Compare all sign-vector pairs on the original chip counts.
    weights = []
    for p, e in factors.items():
        other = prod(t**(b//2) for t, b in factors.items() if t!=p)
        weights.append(sum(1 << (4*other*p**i) for i in range((e+1)//2)))

    def cell(c):
        return (1 << c) if c else 0

    matrix = {}
    for s in labels:
        inv = pow(s, -1, m)
        word = [cell(roots[x]+roots[x*inv%m]) ^ cell(2*roots[x]) for x in reps]
        for t in labels:
            value, prediction = 0, 0
            for x, v in zip(reps, word):
                if h[x]!=h[x*t*t % m]:
                    value ^= v
            for i, weight in enumerate(weights):
                if (signs[s]&signs[t])>>i & 1:
                    prediction ^= weight
            check(value==prediction)
            matrix[s,t] = value
    check(matrix[3,3]!=0)
    hits = 0
    for s in labels:
        for t in labels:
            det = (poly_product(matrix[3,3], matrix[s,t]) ^
                   poly_product(matrix[s,3], matrix[3,t]))
            hits += bool(det)
    expected = ((1 << r)-2)*(1 << (r-1))
    check(hits>=expected)
    if all(e==1 for e in factors.values()):
        check(hits==expected)
    print("modulus, reps, rank, nonzero minors, pairs",
          m, len(reps), r, hits, len(labels)**2)


def actual_minors():
    for n in range(5, 9):
        p, q = FACTORS[n]
        certify(p)
        certify(q)
        check(p*q == (1 << (1 << n))+1)
        if pow(3, (p-1)//2, p)==1:
            p, q = q, p
        check(pow(3, (p-1)//2, p)==p-1 and pow(3, (q-1)//2, q)==1)
        least = next(x for x in range(2, q) if pow(x, (q-1)//2, q)==q-1)
        check(least<p)
        print("index, first diagonal label", n, least)


if __name__ == "__main__":
    for factors in ({257:1}, {65537:1}, {17:1,97:1}, {17:2,41:1},
                    {17:1,41:1,113:1}, {17:3,97:1}):
        check_mod(factors)
    actual_minors()
