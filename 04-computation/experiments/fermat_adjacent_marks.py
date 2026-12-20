"""Exact adjacent pairs, shortened interval and Pascal weights."""
from itertools import combinations, count, product
from math import isqrt, prod

from fermat_multiplicative_degree import DIVISORS, certify


def require(ok):
    if not ok:
        raise ArithmeticError('adjacent marks')


def word_at(s, factors, k=None):
    P = prod(p**e for p, e in factors)
    local = []
    for p, e in factors:
        q = p**e
        lift = (P//q)*pow(P//q, -1, q)
        if k is None:
            good = {x for x in range(q) if (x*x*(x*x-s)) % q == 0}
        else:
            require(e == 1)
            if s == 1:
                good = {0, 1, p-1}
            elif p % 3 == 2:
                good = {0}
            else:
                for a in count(2):
                    z = pow(a, (p-1)//3, p)
                    if z != 1:
                        break
                root = (3*(2*z+1)*pow(2, k//2, p)) % p
                require(root*root % p == 27)
                good = {0, root, p-root}
        local.append([r*lift % P for r in good])
    residues = {sum(t) % P for t in product(*local)}
    answer = {min(y, P-y) for y in residues if y*y % P}
    if P < 10**6:
        direct = {y for y in range(1, P//2+1)
                  if y*y % P and y*y*(y*y-s) % P == 0}
        require(direct == answer)
    return answer


def transform(support, steps):
    row = set(support)
    while steps:
        shift = steps & -steps
        row ^= {x+shift for x in row}
        steps -= shift
    return row


def verify(factors, label, k=None):
    P = prod(p**e for p, e in factors)
    require(P % 3 == 2)
    for p, _ in factors:
        certify(p)
    left = word_at(1, factors, k)
    right = word_at(27, factors, k)
    require(left.isdisjoint(right))
    word = left | right
    pairs = {x for x in word if x+1 in word}
    require(all({x, x+1} <= left for x in pairs))
    c = len(pairs)
    require(c == 2**(len(factors)-1)-1)
    T = (P+2-isqrt(2*P)-1)//3
    small = {x for x in pairs if x < T}
    even = {z for z in left if z <= T and z % 2 == 0 and z*z % P == 1}
    require(small.isdisjoint({(P-1-z)//2 for z in even}))
    require(pairs == small | {(P-1-z)//2 for z in even})
    gaps = set()
    for x, y in combinations(sorted(word), 2):
        h = y-x
        v = h*h
        if (x in left) == (y in left):
            s = 1 if x in left else 27
            g = v*(v-s)**2*(v-4*s)
        else:
            g = v*(v-1)**2*(v-27)**2*((v-28)**2-108)
        require(g % P == 0)
        if h != 1:
            require(h > 2 and (h+11)**14 > P)
            gaps.add(h)
    for u in range(32):
        if (u+12)**14 <= P:
            expected = ((len(word)-2*c)*(1 << u.bit_count())
                        + c*(1 << (u+1).bit_count()))
            require(len(transform(word, u)) == expected)
    if k is not None:
        for t in range(1, k):
            require((1 << t) not in gaps)
            require(len(transform(word, 1 << t)) == 2*len(word))
        for u in range(32):
            row = transform(word, u)
            if (u+12)**14 <= P and u >= 3 and u & (u+1) == 0:
                require((len(row)//2) % 2 == int(c > 0))
    print(label, 'marks', len(left), len(right), 'pairs', c,
          'first third', len(small), len(even))


if __name__ == '__main__':
    for n in range(3, 10):
        k = 1 << n
        factors = DIVISORS.get(n, [])
        primes = factors + [((1 << k)+1)//prod(factors)]
        require(prod(primes) == (1 << k)+1 and len(set(primes)) == len(primes))
        verify([(p, 1) for p in primes], 'F%d' % n, k)
    for sample in [[(17, 1), (97, 1)], [(17, 2), (41, 1)],
                   [(17, 3), (97, 1)], [(17, 1), (97, 1), (193, 1)]]:
        verify(sample, prod(p**e for p, e in sample))
