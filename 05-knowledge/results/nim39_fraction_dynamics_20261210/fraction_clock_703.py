"""Sharp ordered fraction clocks for the physical 19-, 37- and 61-markings."""
from collections import Counter
from math import gcd, isqrt, lcm, prod


def multiplier(i, j, p):
    return pow(2, i, p)*pow(3, j, p) % p


def order(g, p):
    return next(n for n in range(1,p) if pow(g,n,p) == 1)


def height(i, j):
    return max(2**max(0,i)*3**max(0,j), 2**max(0,-i)*3**max(0,-j))


def run(rules, initial, moduli):
    x, y = initial
    counts = Counter()
    length = lcm(*(order(multiplier(2,-1,p), p) for p in moduli))
    for _ in range(length):
        i, j = next((i,j) for i,j in rules if x+i >= 0 and y+j >= 0)
        assert all(multiplier(i,j,p) == multiplier(2,-1,p) for p in moduli)
        counts[i,j] += 1
        x += i
        y += j
    assert (x,y) == initial
    return tuple(counts[rule] for rule in rules)


def main():
    assert [order(2,p) for p in (19,37,61)] == [18,36,60]
    assert all(pow(2,j,p) == 3 for j,p in [(13,19),(26,37),(6,61)])
    pair = [(2,-1),(-34,17)]
    assert run(pair, (0,17), (19,37)) == (17,1)
    triple = [(-70,-19),(-34,35),(38,-37),(2,-1)]
    assert run(triple,(0,26),(19,37,61)) == (1,33,30,26)
    bound = 2**70*3**19
    # Positive or negative valuations of a reduced fraction with this height
    # have absolute value at most floor(log_p(bound)).
    m2 = bound.bit_length()-1
    m3 = next(k for k in range(100) if 3**(k+1) > bound)
    possible = {(i,j) for i in range(-m2,m2+1) for j in range(-m3,m3+1)
                if height(i,j) <= bound and
                all(multiplier(i,j,p)==multiplier(2,-1,p) for p in (19,37,61))}
    assert possible == set(triple)
    factors = (5,7,13,19,37,61,73,181,577,1009)
    assert all(all(p % t for t in range(2,isqrt(p)+1)) for p in factors)
    assert prod(factors) == 3**36 - 2**36
    assert [order(pow(3,18,p),p) for p in factors] == [2,1,1,1,1,5,2,5,8,28]
    assert gcd(3**36 - 2**36, sum(3**(18*j) for j in range(5))) == 61*181
    assert all(pow(3,18,p) != 1 for p in (61,181))
    assert pow(2,7,25) == 3 and order(2,25) == 20
    assert multiplier(38,-37,25) != multiplier(2,-1,25)
    full_moduli = (19,37,5,13,25,61,181)
    full_rules = [(-178,-1),(-178,179),(2,-1)]
    assert run(full_rules,(0,179),full_moduli) == (1,1,178)
    assert max(height(*v) for v in full_rules) == 3**179
    print('19 and 37: period 18, sharp height', 2**34)
    print('19, 37 and 61: period 90, sharp height', bound, 'firings', (1,33,30,26))


if __name__ == '__main__':
    main()
