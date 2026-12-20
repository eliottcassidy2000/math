"""Small labels for the 3-anchored height minor. Requires PARI/GP."""
from collections import Counter
from functools import lru_cache
from math import gcd, isqrt, prod
from subprocess import run

from fermat_multiplicative_degree import DIVISORS


# These are candidate divisors only. PARI constructs and validates certificates
# for all factors, including the computed quotient at every index.
STARTS = {
    **{n: DIVISORS[n] for n in range(5, 10)},
    10: [45592577, 6487031809, 4659775785220018543264560743076778192897],
    11: [319489, 974849, 167988556341760475137, 3560841906445833920513],
}
INDICES = tuple(sorted(STARTS))


def check(ok):
    if not ok:
        raise AssertionError("failed Fermat label check")


def certificate_run():
    factors = {}
    for n in INDICES:
        P = (1 << (1 << n)) + 1
        e, rem = divmod(P, prod(STARTS[n]))
        primes = sorted([*STARTS[n], e])
        check(rem == 0 and primes[0] > 1 and len(set(primes)) == len(primes))
        check(prod(primes) == P)
        factors[n] = primes
    inputs = [p for n in INDICES for p in factors[n]]
    commands = '''
testprime(p) = {my(c=primecert(p)); if(type(c)=="t_INT", if(c!=p,return(0)), if(c[1][1]!=p,return(0))); primecertisvalid(c)};
''' + f'ps={inputs};for(i=1,#ps,print(testprime(ps[i])))\n'
    test = run(["gp", "-q", "-f", "-s", "512M"], input=commands,
               text=True, capture_output=True, check=True)
    if test.stdout.split() != ["1"] * len(inputs):
        raise AssertionError((test.stdout, test.stderr))
    print("certified factors", len(inputs))
    return factors


def odd_sign(a, p):
    """Jacobi sign bit, with p odd positive and gcd(a,p)=1."""
    v = 0
    a %= p
    while a:
        while a % 2 == 0:
            a //= 2
            v ^= p % 8 in (3, 5)
        v ^= (a % 4 == p % 4 == 3)
        a, p = p % a, a
    check(p == 1)
    return v


def dot(x, y):
    return (x & y).bit_count() & 1


def rank(words):
    basis = {}
    for v in words:
        while v:
            i = v.bit_length()
            if i not in basis:
                basis[i] = v
                break
            v ^= basis[i]
    return len(basis)


def gram_rank(vectors):
    return rank(sum(dot(v, w) << i for i, w in enumerate(vectors))
                for v in vectors)


def analyze(n, factors):
    k = 1 << n
    P = (1 << k) + 1
    r = len(factors)
    J = 1 + (1 << (k // 2))

    def signs(s):
        return sum(odd_sign(s, p) << i for i, p in enumerate(factors))

    lam = signs(3)
    check(dot(lam, lam) == 1)
    check(signs(J) == sum((p % (8*k) == 4*k+1) << i
                          for i, p in enumerate(factors)))

    @lru_cache(None)
    def project(s):
        v = signs(s)
        return v ^ (lam if dot(v, lam) else 0)

    def minor(s, t):
        return dot(project(s), project(t))

    profile = []
    previous = (0, 0)
    first = None
    for x in range(1, 44):
        vectors = [project(s) for s in range(1, x + 1)]
        dims = rank(vectors), gram_rank(vectors)
        if dims != previous:
            profile.append((x, *dims))
            previous = dims
        if first is None and dims[1]:
            first = next((s, x) for s in range(1, x + 1) if minor(s, x))
    check(previous == (r-1, r-1))
    check(first == {5: (5, 5), 6: (5, 5), 7: (7, 7), 8: (29, 29),
                    9: (13, 17), 10: (7, 7), 11: (5, 5)}[n])
    check(next((s for s in range(1,44) if minor(s,s)), None)
          == {5:5, 6:5, 7:7, 8:29, 9:None, 10:7, 11:5}[n])
    check((lam == (1 << r)-1) == (n == 9))
    jmask = project(J)
    conductor = prod(p for i, p in enumerate(factors) if jmask >> i & 1)
    first_J = next((s for s in range(1, 44) if minor(s, J)), None)
    check(first_J == {5: 5, 6: 5, 7: 7, 8: None, 9: 13, 10: 5, 11: 23}[n])
    check(minor(23, J) == odd_sign(conductor, 23) == (n != 8))
    check((jmask == 0) == (n == 8))
    check(minor(23, J) or minor(43, 43))
    print(n, "anchor", format(lam, f"0{r}b"), "first", first,
          "rank changes", profile, "J mask", format(jmask, f"0{r}b"),
          "D_J mod 23", conductor % 23, "least s against J", first_J)

    # Check the complete original mark histogram, retaining multiplicities.
    marks = [1 + (1 << i) for i in range(2, k-1)]
    hist = Counter(map(project, marks))
    hits = sum(ci*cj*dot(i, j) for i, ci in hist.items() for j, cj in hist.items())
    diag = sum(ci*dot(i, i) for i, ci in hist.items())
    check(hits == [289, 784, 4761, 12544, 92822, 469688, 1977761][n-5])
    check(diag == [17, 28, 69, 112, 0, 546, 1045][n-5])
    if n == 9:
        check(hist == {0: 135, 3: 127, 5: 109, 6: 138})
    check(all((minor(23, u) ^ minor(23, (J*u) % P)) == (n != 8) for u in marks))
    print(n, "original marks", sorted(hist.items()), "ordered hits", hits, "diag", diag)

    # Matching lower bounds use rank 4 at F11, and the forced F8 entries.
    for labels in ((5, 33, 65, 129), (5, 11, 13, 43), (5, 17, 23, 41)):
        check(gram_rank([project(s) for s in labels]) == r-1)
    if n == 8:
        check(all(project(1 + (1 << i)) == 0 for i in range(2, 7)))
        check([s for s in range(1, 41) if project(s)] == [29])
    if n == 11:
        check(project(29) == 0)
    return project


def is_prime_label(s):
    return s > 1 and all(s % a for a in range(2, isqrt(s)+1))


def common_tests(data, factors):
    product = prod(p for n in INDICES for p in factors[n])
    labels = [s for s in range(1, 948) if gcd(s, product) == 1]
    columns = {s: [data[n](s) for n in INDICES] for s in labels}

    def first_pair(choices, allow_diagonals):
        for j, t in enumerate(choices):
            for s in choices[:j+1]:
                if all(dot(a, b) or (allow_diagonals and (dot(a, a) or dot(b, b)))
                       for a, b in zip(columns[s], columns[t])):
                    return s, t

    # The order is increasing max label followed by increasing smaller label.
    two = first_pair(labels, True)
    fixed = first_pair(labels, False)
    prime = first_pair([s for s in labels if is_prime_label(s)], False)
    check((two, fixed, prime) == ((23, 43), (203, 469), (107, 947)))
    print("first two-label set, fixed pair, prime pair", two, fixed, prime)


if __name__ == "__main__":
    primes = certificate_run()
    rows = {n: analyze(n, primes[n]) for n in INDICES}
    common_tests(rows, primes)
