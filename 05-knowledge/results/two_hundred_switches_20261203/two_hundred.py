"""Exact checks for the triangle, square-sum, Monster and level-eleven catalogue."""
from collections import Counter
from itertools import combinations, permutations
from math import comb, isqrt, prod


def triangle_pairs():
    solutions = []
    for a in range(1, 11):
        if 100 % a == 0:
            b = 100 // a
            if b > a and (a+b) % 2:
                solutions.append((b-a,b+a))
    assert sorted(solutions) == [(15,25),(21,29),(99,101)]
    for t, u in solutions:
        assert (u*u-t*t)//2 == 200
    for t, expected in ((15, (0,2)), (25, (3,5))):
        m = 36*t**6+144*t**3+122*t*t+14*t
        assert ((m-1)%7, (m+1)%7) == expected
    # For square-sum common neighbours of x,x+200 the two square roots
    # are b-a and b+a with ab=50.
    root_pairs = [(50//a-a,50//a+a) for a in range(1,8) if 50 % a == 0]
    assert sorted(root_pairs) == [(5,15),(23,27),(49,51)]
    assert sorted(r*r-113 for r,_ in root_pairs if r*r>113) == [416,2288]
    assert all(r*r <= 2447 for r,_ in root_pairs)


def edges(r):
    t = 2*r+1
    n = (t*t+1)//2
    diamond = {(a,b) for a in range(-r,r+1) for b in range(-r,r+1)
               if abs(a)+abs(b) <= r}
    label = {(a+t*b)%n:(a,b) for a,b in diamond}
    assert len(label) == n == len(diamond)
    return diamond, {frozenset((v,label[(key+s)%n]))
                     for key,v in label.items() for s in (1,t)}


def lee_checks():
    small, a = edges(7)
    big, b = edges(12)
    assert small <= big
    assert Counter(abs(x)+abs(y) for x,y in big-small) == {8:32,9:36,10:40,11:44,12:48}
    assert (len(a&b),len(a-b),len(b-a)) == (196,30,430)
    assert all(e <= small for e in a-b)
    assert 4*8*5+4*comb(5,2) == len(big-small)
    assert [2*((t*t+1)//2)*comb(t,t//2)//t for t in (15,25)] == [96954,130215512]


def eta_coefficients(last):
    # Euler's pentagonal theorem gives each of the four eta factors sparsely.
    poly = [0]*(last+1)
    poly[1] = 1
    for step in (1,1,11,11):
        terms = [(0,1)]
        k = 1
        while step*k*(3*k-1)//2 <= last:
            for sign in (-1,1):
                terms.append((step*k*(3*k+sign)//2,(-1)**k))
            k += 1
        dest = [0]*(last+1)
        for shift, value in terms:
            for i in range(1, last-shift+1):
                dest[i+shift] += value*poly[i]
        poly = dest
    return poly


def curve_cardinality(p):
    residues = {i*i%p for i in range(1,p)}
    count = 1
    for x in range(p):
        disc = (4*(x**3-x*x-10*x-20)+1)%p
        count += 1 if disc == 0 else 2*int(disc in residues)
    return count


def curve_add(P, Q, p):
    if P is None or Q is None:
        return P if Q is None else Q
    x,y = P
    u,v = Q
    if x == u and (y+v+1)%p == 0:
        return None
    a,b = (3*x*x-2*x-10,2*y+1) if P == Q else (v-y,u-x)
    slope = a * pow(b,-1,p)%p
    sx = (slope*slope+1-x-u)%p
    return sx,(-1-y-slope*(sx-x))%p


def newform_checks():
    coeffs = eta_coefficients(3761)
    assert [coeffs[i] for i in (2,3,5,8,11,15,25,112,200,312)] == [-2,-1,1,0,1,-1,-4,8,0,0]
    wanted = {113:9,313:-1,233:24,2447:3,2647:38,3761:-88,65537:288}
    shell = [0]*3762
    for x in range(-80,81):
        for y in range(-80,81):
            n=x*x+x*y+3*y*y
            if n < len(shell):
                shell[n] += 1
    # Q=(x+y/2)^2+11y²/4 bounds |y|<=36 and |x|<80 here.
    for p,tr in wanted.items():
        assert curve_cardinality(p) == p+1-tr
        if p < len(shell):
            assert tr == coeffs[p]
            assert 5*sum(shell[j]*shell[p-j] for j in range(p+1)) == 12*(p+1)+8*tr
    assert sum(shell[j]*shell[200-j] for j in range(201)) == 1116
    # Full cyclicity at both comparison primes via a generator.
    for p,order in ((113,105),(313,315)):
        for x in range(p):
            generator = None
            for y in range(p):
                if (y*y+y-(x**3-x*x-10*x-20))%p:
                    continue
                point = (x,y)
                Q = point
                k = 1
                while Q is not None:
                    Q = curve_add(Q,point,p)
                    k += 1
                if k == order:
                    generator = point
                    break
            if generator is not None:
                break
        assert generator is not None
        print('level 11:',p,'cyclic order',order,'generator',generator)


def prime_step():
    before = [286,316,376,240,480,193,131,263,104]
    after = before.copy()
    assert before[0] & (1 << 8)
    after[0] ^= 1 << 8
    after[8] ^= 1
    def words(board):
        return {w for w in permutations(range(9))
                if all(board[v] & (1 << u) for v,u in zip(w,w[1:]))}
    old, new = words(before), words(after)
    assert (len(old),len(new),len(old & new),len(old-new),len(new-old)) == (2447,2647,2117,330,530)
    # Physical labels for core 0 and 8, then old suffix ranks 9,10,11.
    core_a,core_b,mark,r10,r11 = 1,15,7,2,9
    assert all(isqrt(v)**2 == v for v in (core_a+core_b, mark+r10, mark+r11))
    initial = (3,8,9,14,15)
    final = (3,8,11,14,15)
    assert [1+2*sum(comb(j+1,3) for j in ranks) for ranks in (initial,final)] == [2447,2647]
    print('actual +200 core flip: 330 lost, 530 gained, 2117 retained')


def catalogue_checks():
    r = 2**5*3**7*5**3*7**4*11*13**2*29*41*59*71
    def valuation(n,b):
        v=0
        while n%b==0:
            n//=b
            v+=1
        return v
    bases = (4,2,5,3,7,13)
    assert [valuation(r,b) for b in bases] == [2,5,3,7,4,2]
    assert [valuation(r//2,b) for b in bases] == [2,4,3,7,4,2]
    assert [d for d in range(2,26) if 12%(d-1)==0] == sorted(bases)
    assert (2**13-13*2**5+12*2)//39 == 200
    # A directed K5,5 square up to rotation is an unoriented pair in each
    # bank with one of two orientations. Dihedral distance separates the orbits.
    pairs = list(combinations(range(5),2))
    def dist(p):
        d=p[1]-p[0]
        return min(d,5-d)
    types = Counter(tuple(sorted((dist(i),dist(j)))) for i in pairs for j in pairs)
    assert sorted(2*v for v in types.values()) == [50,50,100]
    assert prod((2,10,10)) == 200


if __name__ == '__main__':
    triangle_pairs()
    lee_checks()
    newform_checks()
    catalogue_checks()
    prime_step()
    print('All gap-200, Lee, norm-shell, degree and orbit checks passed.')
