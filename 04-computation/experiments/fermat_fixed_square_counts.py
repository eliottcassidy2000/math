"""Direct tests of fixed square counts, low bits and the anchored binary rank."""
from itertools import product
from math import gcd, prod


def require(condition):
    if not condition:
        raise ArithmeticError('fixed square test')


def rank(rows):
    pivots = {}
    for r in rows:
        while r:
            j = r.bit_length()
            if j not in pivots:
                pivots[j] = r
                break
            r ^= pivots[j]
    return len(pivots)


def control(factors):
    m = prod(p**e for p, e in factors)
    r = len(factors)
    require(all(p % 16 == 1 for p, _ in factors))

    def signs(s):
        return tuple(int(pow(s, (p-1)//2, p) != 1) for p, _ in factors)

    def jac(s):
        return sum(b*e for b, (_, e) in zip(signs(s), factors)) % 2

    require(jac(3) == 1)
    reps = {}
    for a in range(1, m):
        if gcd(a, m) == 1:
            reps.setdefault(signs(a), a)
        if len(reps) == 2**r:
            break
    require(len(reps) == 2**r)
    reps[signs(3)] = 3
    units = list(reps.values())

    # Accumulate the one-round half count directly.
    half = [0]*m
    for x in range(1, (m+1)//2):
        half[x*x % m] += 1
    fixed = [x for x in range(1, m) if x*x % m == x]
    require(len(fixed) == 2**r-1)
    cache = {}

    def read(s):
        s %= m
        if s not in cache:
            pile = [half[x*s % m] for x in fixed]
            count = sum(pile)
            positive = r-sum(signs(s))
            require(count % 8 == ((3**positive-1)//2) % 8)
            # For each nonempty support read its first occupied binary digit.
            for x, height in zip(fixed, pile):
                active = [j for j, (p, _) in enumerate(factors) if x % p]
                require(bool(height) == all(not signs(s)[j] for j in active))
                if height:
                    require((height & -height) == 1 << (len(active)-1))
            # Independent cubic and quartic point counts.
            cubic = quartic = 0
            for y in range(1, (m+1)//2):
                z = y*y % m
                cubic += y*(z-s) % m == 0
                quartic += z != 0 and z*(z-s) % m == 0
            require(cubic == (3**positive-1)//2 and quartic == count)
            cache[s] = (count & 1) + 2*((count >> 2) & 1), pile, count
        return cache[s]

    def d(s):
        return (read(1)[0] - read(s)[0]) % 4

    def B(s, t):
        x = (d(s)+d(t)-d(s*t)) % 4
        require(x % 2 == 0)
        ans = x//2
        require(ans == sum(i*j for i, j in zip(signs(s), signs(t))) % 2)
        f, g, h = read(1)[1], read(s)[1], read(t)[1]
        require(ans == sum((a ^ b) & (a ^ c) & 1
                           for a, b, c in zip(f, g, h)) % 2)
        return ans

    def table_rank(fn):
        return rank(sum(fn(s, t) << i for i, t in enumerate(units))
                    for s in units)

    def minor(s, t):
        return B(s, t) ^ (jac(s) & B(3, t))

    require(table_rank(B) == r and table_rank(minor) == r-1)
    hits = sum(minor(s, t) for s, t in product(units, repeat=2))
    require(hits == 2**(2*r-1) - 2**r)
    require(read(27)[0] == read(3)[0])
    print(m, 'counts', read(1)[2], read(27)[2],
          'pivot', B(3, 3), 'ranks', r, r-1, 'hits', hits)


def sieve_certificate(z, tenth, norm):
    # Outward integer bounds on G and G times the l1 norm.
    scale = 10**9
    phi = list(range(z+1))
    squarefree = [True]*(z+1)
    sigma = [1]*(z+1)
    for p in range(2, z+1):
        if phi[p] == p:
            for v in range(p, z+1, p):
                phi[v] = phi[v]//p*(p-1)
                sigma[v] *= p+1
            for v in range(p*p, z+1, p*p):
                squarefree[v] = False
    pool = [d for d in range(1, z+1) if squarefree[d] and gcd(d, 6) == 1]
    lower = sum(scale//phi[d] for d in pool)
    upper = sum((sigma[d]*scale+phi[d]-1)//phi[d] for d in pool)
    require(10*lower > tenth*scale and upper < norm*lower)
    print('sieve D, scale, G lower, G*L upper', len(pool), scale, lower, upper)


def constants():
    from fractions import Fraction as F
    from math import factorial

    def exp_lower(x, d=24):
        return sum(x**j/F(factorial(j)) for j in range(d+1))

    require(exp_lower(F(1), 8)+F(10, 9*factorial(9)) < F(2719, 1000))
    require(exp_lower(F(1, 5)) > F(39, 32))
    require(exp_lower(F(8)) > F(96, 10)*256)
    require(exp_lower(F(7, 3)) > 10)
    require(F(1, 40)+F(9, 2048)+F(7, 3*59) < F(69, 1000))
    require(F(117, 10)*F(931, 2719) > F(4001, 1000))
    require(F(33, 32)**32 > 2)
    require(2250001*59 < 2**27 and 62501*2048 < 2**27)
    require(F(2**33, 70**2) > 10**6)
    for n in range(33, 37):
        wheel = tuple(pow(pow(2, 1 << n, p)+1, (p-1)//2, p) for p in (3, 41, 31))
        require(wheel == (2, 40, 1 if n % 2 else 30))
        print('wheel', n, wheel)


if __name__ == '__main__':
    sieve_certificate(2048, 32, 250)
    sieve_certificate(16000, 39, 1500)
    constants()
    for sample in [[(257, 1)], [(65537, 1)], [(17, 1), (97, 1)],
                   [(17, 2), (113, 1)], [(17, 3), (97, 1)],
                   [(17, 1), (97, 1), (193, 1)]]:
        control(sample)
