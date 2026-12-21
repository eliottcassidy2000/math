"""Affine tournament phases, Gaussian square coordinates and reversal."""
from collections import Counter
from itertools import combinations, permutations, product
from math import prod

E = tuple(combinations(range(5), 2))
AFF = tuple(tuple((a*j+b) % 5 for j in range(5)) for a in range(1, 5) for b in range(5))
SIGMA = (0, 2, 1, 3)
SIGNS = {1: (1,1), 2: (-1,1), 4: (-1,-1), 3: (1,-1)}


def check(ok, *where):
    if not ok:
        raise ArithmeticError(where)


def sign(t, x, y):
    x, y = x % 5, y % 5
    k = E.index(tuple(sorted((x,y))))
    return (1 if t >> k & 1 else -1) * (1 if x < y else -1)


def relabel(t, p):
    return sum((sign(t, p[i], p[j]) > 0) << k for k, (i,j) in enumerate(E))


def normalize(t):
    # 3 is the inverse of 2 in F_5.
    phase = {(1,1): 0, (-1,1): 1, (-1,-1): 2, (1,-1): 3}
    w = [phase[sign(t, i-3, i+3), sign(t, i-1, i+1)] for i in range(5)]
    r = -sum(w) % 4
    u = [0]*5
    for i in range(5):
        u[i*2**r % 5] = (w[i]+r) % 4
    low = tuple(x % 2 for x in u)
    high = tuple((x//2) ^ (sum(low)//2 % 2) for x in u)
    check(sum(low) % 2 == sum(high) % 2 == 0)
    return low, high


def centered(row):
    if not any(row):
        return 0, None
    centers = [c for c in range(5) if all(row[i] == row[(2*c-i)%5] for i in range(5))]
    check(len(centers) == 1)
    c = centers[0]
    check(not row[c])
    return row[(c+1)%5]+2*row[(c+2)%5], c


def cell(low, high):
    r, a = centered(low)
    s, b = centered(high)
    s = SIGMA[s]
    if not r or not s or a == b:
        return 6+r, s
    h, k = SIGNS[(b-a) % 5]
    return (5+h*(2*r-1))//2, (5+k*(2*s-1))//2


def turn(low, high):
    def move(row):
        return tuple(row[2*j%5] for j in range(5))
    return move(high), move(low)


def square_map(pt):
    x, y = pt
    return (5-y,x) if x < 6 else (6+y,x-6)


def red(pt):
    x, y = pt
    return x % 2, y % 2, (x+5*y) % 13


def phase_test():
    labels = {}
    for t in range(1024):
        words = normalize(t)
        key = min(relabel(t, p) for p in AFF)
        pt = cell(*words)
        check(labels.setdefault(key, pt) == pt)
        check(cell(*turn(*words)) == square_map(pt))
        check(cell(*normalize(t ^ 1023)) == square_map(square_map(pt)))
    domain = set(product(range(6),repeat=2)) | set(product(range(6,10),range(4)))
    check(len(labels) == 52 and set(labels.values()) == domain)
    check(len({red(p) for p in domain}) == 52)
    for x,y in domain:
        image = (5-y,x) if x < 6 else (9-y,x-6)
        check(red(image) == red((5-y,x)))
    print('affine types', len(labels), 'fixed by turn and by reversal',
          sum(square_map(p) == p for p in domain),
          sum(square_map(square_map(p)) == p for p in domain))


def walsh():
    degrees = Counter()
    defect = Counter()
    fixed = Counter()
    for p in permutations(range(5)):
        image = []
        for i,j in E:
            a,b = p[i],p[j]
            image.append((E.index(tuple(sorted((a,b)))), 1 if a < b else -1))
        remaining = set(range(10))
        factors = []
        while remaining:
            j = next(iter(remaining))
            d, s = 0, 1
            while j in remaining:
                remaining.remove(j)
                j, u = image[j]
                s *= u
                d += 1
            factors.append((d,s))
        bad = [d for d,s in factors if s < 0]
        kind = tuple(sorted(d for d,s in factors if s < 0)), len(factors)
        if len(bad) == 1:
            defect[kind] += bad[0] * 2**(len(factors)-1)
        if all((-1)**d == s for d,s in factors):
            fixed[kind] += 2**len(factors)
            check(sum(i == j for i,j in enumerate(p)) == 1
                  and all(p[p[i]] == i for i in range(5)))
        for bits in product(range(2), repeat=len(factors)):
            degrees[sum(d*b for b,(d,s) in zip(bits,factors))] += prod(
                s for b,(d,s) in zip(bits,factors) if b)
    check(defect == {((1,),7): 640, ((1,),3): 80, ((2,),3): 240}, defect)
    check(fixed == {((1,1),6): 960}, fixed)
    check(all(n % 120 == 0 for n in degrees.values()))
    coeff = [degrees[j]//120 for j in range(11)]
    check(sum(j*m for j,m in enumerate(coeff)) == 52)
    check(sum((-1)**j*m for j,m in enumerate(coeff)) == 8)
    print('signed Walsh coefficients', coeff)


if __name__ == '__main__':
    phase_test()
    walsh()
