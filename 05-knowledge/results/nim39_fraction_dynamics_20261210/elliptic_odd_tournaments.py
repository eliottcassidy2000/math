"""Exact Singer mark sign chambers and split Weierstrass j-values."""
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, product
from math import isqrt


def mark_census():
    line = (0, 1, 3, 9)
    assert {((a-b) % 13) for a in line for b in line if a != b} == set(range(1,13))
    scores = defaultdict(Counter)
    chambers = Counter()
    invariant = Counter()
    for choice in product((1,-1),repeat=6):
        def sign(d):
            d %= 13
            return choice[d-1] if d < 7 else -choice[12-d]
        signature = tuple(sorted(sum(sign(b-a) > 0 for b in line if b != a) for a in line))
        changes = sum(x != y for x,y in zip(choice,choice[1:]))
        scores[signature][changes] += 1
        negatives = [i for i,z in enumerate(choice) if z < 0]
        if not negatives or negatives[-1]-negatives[0]+1 == len(negatives):
            chambers[signature] += 1
        if all(sign(d) == sign(3*d) for d in range(1,13)):
            invariant[3+2*changes] += 1
    assert sum(chambers.values()) == 22 and invariant == {7:2,9:2}
    for key in sorted(scores):
        print('score',key,'by sign changes',[scores[key][i] for i in range(6)],
              'Weierstrass chambers',chambers[key])
    print('tripling-invariant masks by least pole', invariant)


def split_census(p):
    squares = {x*x % p for x in range(1,p)}
    by_j = {}
    distinct_models = Counter()
    for a,b in combinations(range(p),2):
        c = (-a-b) % p
        if c <= b:
            continue
        roots = (a,b,c)
        A = (a*b + b*c + c*a) % p
        B = -a*b*c % p
        disc = (4*A**3 + 27*B*B) % p
        assert disc
        j = 1728*4*A**3*pow(disc,-1,p) % p
        cyclic = all(sum((x-y) % p in squares for y in roots if x != y) == 1
                     for x in roots)
        if j in by_j:
            assert by_j[j] == cyclic
        by_j[j] = cyclic
        distinct_models[cyclic] += 1
        if p <= 43:
            order = 1+sum(1 if not v else 2 if v in squares else 0
                          for x in range(p) for v in [(x**3+A*x+B)%p])
            assert order % 8 == (4 if cyclic else 0)
    assert distinct_models[True] == (p*p-1)//24
    assert distinct_models[False] == (p-1)*(p-3)//8
    assert sum(by_j.values()) == (Fraction(p+1,24) + Fraction(p%8==3,2)
                                  + Fraction(2*(p%3==1),3))
    assert len(by_j)-sum(by_j.values()) == Fraction(p-3,8) + Fraction(p%8==7,2)
    if p == 19:
        print('p=19 j, cyclic', sorted(j for j in by_j if by_j[j]),
              'transitive', sorted(j for j in by_j if not by_j[j]))


def isogeny_census():
    p = 7
    sheets = [{(x,y) for x in range(p) for y in range(p)
               if (y*y-x**3-A*x-5) % p == 0} for A in (0,3)]
    assert list(map(len,sheets)) == [6,6]
    G = 3,2
    point = G
    old, new = set(), set()
    image = set()
    for step in range(1,7):
        x,y = point
        inv = pow(x-4,-1,p)
        X = (x+5*inv+3*inv**2) % p
        slope = (1-5*inv**2-6*inv**3) % p
        Y = y*slope % p
        image.add((X,Y))
        if y in (1,2,4):
            old.add(step)
        if Y in (1,2,4):
            new.add(step)
        if step < 6:
            u,v = G
            m = (3*x*x*pow(2*y,-1,p) if point == G else (v-y)*pow(u-x,-1,p))
            t = (m*m-x-u) % p
            point = t, (m*(x-t)-y) % p
    assert image == sheets[1]
    assert old == {1,2,4} and new == {1,2,3}
    for D,want in ((old,[2,2,2]),(new,[1,2,3])):
        assert sorted(sum((u-d)%p in D and -u%p in D for u in range(p))
                      for d in D) == want
    print('isogeny jumps', sorted(old), sorted(new))


def elliptic_singer_census():
    p = 7
    squares = {1,2,4}
    points = [(x,y) for x in range(p) for y in range(p) if (y*y-x**3-3)%p == 0]
    assert len(points) == 12
    G = 1,2
    orbit = [None,G]
    x,y = G
    for k in range(2,13):
        u,v = G
        m = 3*x*x*pow(2*y,-1,p) if k==2 else (v-y)*pow(u-x,-1,p)
        new_x = (m*m-x-u)%p
        x,y = new_x,(m*(x-new_x)-y)%p
        orbit.append((x,y))
    assert set(orbit[1:]) == set(points)
    assert all(orbit[3*i%13] == (2*x%p,y) for i,(x,y) in enumerate(orbit[1:],1))
    jumps = {i for i in range(1,13) if orbit[i][1] in squares}
    line = (0,1,3,9)
    cyclic = singer = both = 0
    for a,b,c in combinations(range(13),3):
        if not ((b-a)%13 in jumps)==((c-b)%13 in jumps)==((a-c)%13 in jumps):
            continue
        cyclic += 1
        if any(all((x-t)%13 in line for x in (a,b,c)) for t in range(13)):
            singer += 1
            both += (a+b+c)%13==0
    assert (cyclic,singer,both)==(91,13,1)
    print('elliptic Singer triangles: all, on a projective line, on both',cyclic,singer,both)


def ternary_census():
    for k in range(1,8):
        size = 3**k
        def sign(d):
            while d % 3 == 0:
                d //= 3
            return d%3 == 1
        changes = sum(sign(d) != sign(d+1) for d in range(1,(size-1)//2))
        assert 3+2*changes == 2*3**(k-1)+1


if __name__ == '__main__':
    mark_census()
    isogeny_census()
    elliptic_singer_census()
    for prime in range(7,128,4):
        if all(prime%d for d in range(2,isqrt(prime)+1)):
            split_census(prime)
    ternary_census()
    print('split j census for primes 7..127 congruent to 3 mod 4; ternary depths 1..7 passed')
