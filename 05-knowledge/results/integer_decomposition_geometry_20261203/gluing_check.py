"""Exact controls for additive and multiplicative pair fibres, with positive atoms."""
from collections import defaultdict
from itertools import combinations, combinations_with_replacement, product
from math import comb, gcd, isqrt, prod


def is_prime(x):
    return x > 1 and all(x % d for d in range(2, isqrt(x) + 1))


def first_collision(sequence, cutoff):
    values = []
    n = 1
    while sequence(n) <= cutoff:
        values.append(sequence(n))
        n += 1
    pairs = defaultdict(list)
    for a, b in combinations(values, 2):
        if a+b <= cutoff:
            pairs[a+b].append((a,b))
    target = min(N for N, p in pairs.items() if len(p) >= 2)
    two = pairs[target]
    assert len(two) == 2 and (target % 2 or target//2 not in values)
    d1, d2 = [b-a for a,b in two]
    length = (d1 + d2)//gcd(d1,d2)
    first_k = length//gcd(length,2)
    return target,two,first_k


def figurates():
    rows = (
        ('triangular',lambda n:n*(n+1)//2,16,9),
        ('square',lambda n:n*n,65,16),
        ('tetrahedral',lambda n:n*(n+1)*(n+2)//6,140,16),
        ('octahedral',lambda n:n*(2*n*n+1)//3,490,343),
        ('cube',lambda n:n**3,1729,999),
    )
    for name, term, cutoff, k in rows:
        n, pairs, actual = first_collision(term,cutoff)
        assert (n,actual) == (cutoff,k)
        print(name, n, pairs, 'first defective level', k)
    assert 198+488 == 686 and 198*489+488*146 == 343*490


def square_prime_cubes():
    def pairs(n):
        return [(x*x, n-x*x) for x in range(1, isqrt(n//2)+1)
                if isqrt(n-x*x)**2 == n-x*x]

    for p in range(5, 100, 4):
        if not is_prime(p):
            continue
        [(a_squared, b_squared)] = pairs(p)
        square_pairs = pairs(p**3)
        assert len(square_pairs) == 2
        gap1, gap2 = (high-low for low, high in square_pairs)
        primitive_length = (gap1+gap2)//gcd(gap1, gap2)
        first_failure = primitive_length//gcd(primitive_length, 2)
        assert 2*first_failure == p*p + abs(p*p - 16*a_squared*b_squared)
        assert 2*first_failure >= p*p+1
    assert 25*121 + 39*25 == 32*125
    print('Square gaps at every split prime cube with p < 100 match the Gaussian formula.')


def goldbach():
    first_pair, first_four = None,None
    for n in range(4,26,2):
        pairs = [(a,n-a) for a in range(2,n//2+1) if is_prime(a) and is_prime(n-a)]
        gaps = [b-a for a,b in pairs if a != b]
        midpoint = any(a == b for a,b in pairs)
        if len(gaps) > 1 and first_pair is None:
            first_pair = n
        eligible = sorted({x for pair in pairs for x in pair})
        for k in range(1,6):
            actual = sum(sum(word) == k*n for word in combinations_with_replacement(eligible,2*k))
            predicted = 0
            for z in product(range(-2*k,2*k+1),repeat=len(gaps)):
                weight = sum(map(abs,z))
                if sum(a*b for a,b in zip(z,gaps)) or (weight % 2 and not midpoint):
                    continue
                left = k - (weight+1)//2
                if left >= 0:
                    predicted += comb(left+len(pairs)-1,len(pairs)-1)
            assert actual == predicted
            glued = comb(k+len(pairs)-1,len(pairs)-1)
            if actual > glued and k == 2 and first_four is None:
                first_four = n
            if n == 16 and k <= 4:
                assert actual - glued == (2 if k == 4 else 0)
    assert (first_pair, first_four) == (16,24)
    print('Goldbach eligible alphabets and full count formula checked through 24 at levels 1–5.')


def valuations(n):
    ans = []
    for p in range(2,n+1):
        if n % p:
            continue
        exp = 0
        while n % p == 0:
            n //= p
            exp += 1
        ans.append(exp)
    return tuple(sorted(ans))


def product_controls():
    proper = {(1,), (2,), (3,), (4,), (1,1), (1,2), (1,1,1)}
    units = {(1,), (2,), (1,1)}
    for n in range(2,401):
        for include_units, safe in [(False,proper),(True,units)]:
            atoms = [d for d in range(1,n+1) if n%d == 0 and (include_units or 1<d<n)]
            hostile = next((w for w in combinations_with_replacement(atoms,4)
                            if prod(w) == n*n and all(a*b != n for a,b in combinations(w,2))),None)
            assert (hostile is None) == (valuations(n) in safe)
    print('Four-factor test agrees with both complete exponent classifications through M=400.')


if __name__ == '__main__':
    figurates()
    square_prime_cubes()
    goldbach()
    product_controls()
