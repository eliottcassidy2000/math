"""Exact centered tetrahedral neighbors and classification of integer-affine four-row successors."""
from itertools import combinations_with_replacement
from math import isqrt


def tetra(index):
    return (index**3-index)//6


def height(indices):
    return sum(map(tetra,indices))


def orbit(u,v):
    images = []
    for _ in range(3):
        images.append((u,v))
        assert (u-v)%2 == 0
        u,v = (-u-3*v)//2, (u-v)//2
    assert (u,v) == images[0]
    return images


def norm_pairs(q):
    pairs = []
    for v in range(isqrt(q//3)+1):
        n = q-3*v*v
        u = isqrt(n)
        if u*u == n:
            pairs.append((u,v))
    return sorted(pairs)


def classify():
    candidates = []
    for t in range(-24,25):
        if t==0 or 24%t:
            continue
        numerator = 24//t + 728*t*t - 32
        if numerator%3:
            continue
        d = numerator//3
        assert d>0
        for low in range(1,isqrt(d)+1):
            if d%low:
                continue
            high = d//low
            if (high-low)%6 or (high+low)%2:
                continue
            a_spread = (high-low)//6
            b_spread = (high+low)//2
            if (a_spread-t)%2 or (b_spread-t)%2:
                continue
            a,b = (-9*t-a_spread)//2, (-9*t+a_spread)//2
            e,f = (t-b_spread)//2, (t+b_spread)//2
            q2 = a*a+b*b+3*(e*e+f*f)
            assert q2%2==0 and (a+b+9*(e+f))==0 and height((a,b,e,f))==1
            candidates.append((t,q2//2,a,b,e,f))
    return sorted(candidates)


def local_census():
    mark = tetra(25)
    assert mark == 2600
    qs = [tuple(sorted([7-u,7+u,21-v,21+v])) for u,v in orbit(-1,-3)]
    assert all(height(q)+mark==5988 for q in qs)
    # Nondecreasing quadruples, with a single designated index 1 for each zero.
    out = [q for q in combinations_with_replacement(range(1,28),4)
           if height(q)+mark==5989]
    assert tetra(28)>5989-mark
    assert out==[(1,6,20,23),(1,9,18,24),(2,7,7,27),(10,13,15,24),(14,14,14,23)]
    assert tetra(9)-tetra(6)-tetra(8)==1
    print('At 5988:', qs, 'successors besides the common 25:', out)


def check_pell():
    # Second pencil interchanges x,y and incorporates its factor of 9 into L.
    cases = [
        (6141, -138908, 1279,17, 16167915925315906726189413449,206316752603451214753512540),
        (3973, -355796, 2773,45, 31309027849,496718460),
    ]
    for d,n,xx,yy,a,b in cases:
        assert a*a-d*b*b==1
        step_a, step_b = a*a+d*b*b, 2*a*b
        centers = []
        for _ in range(4):
            assert xx*xx-d*yy*yy==n
            if d==6141:
                t,rem = divmod(xx+768,2047)
                assert rem==0 and (yy-t)%2==0
                x,y,z = 8*t-2,(yy-t)//2,(yy+t)//2
            else:
                t,rem = divmod(xx+1200,3973)
                assert rem==0 and yy%3==0 and (yy//3-3*t)%2==0
                y,x,z = 10*t-2,(yy//3-3*t)//2,(yy//3+3*t)//2
            assert (x%4,y%4,z%4)==(2,0,1)
            assert tetra(x)+tetra(y)+1==tetra(z)
            c,u = (x+y)//2, (y-x)//2
            centers.append(c)
            phases = {tuple(sorted((c-r,c+r,3*c-s,3*c+s))) for r,s in orbit(u,3)}
            assert len(phases)==3 and all(min(q)>=2 for q in phases)
            totals = {height(q)+tetra(25) for q in phases}
            assert len(totals)==1
            lower = totals.pop()
            upper = height((z,3*c-3,3*c+3,25))
            assert lower+1==upper and upper+tetra(2)==lower+2
            xx,yy = step_a*xx+d*step_b*yy,step_b*xx+step_a*yy
        assert centers[0]==7 and centers==sorted(centers)
        print('Pell conic',d,'first center after 7:',centers[1])


if __name__=='__main__':
    local_census()
    check_pell()
    rows = classify()
    assert rows == [(2,45607,-49,31,-120,122),(3,1996,-16,-11,-23,26),
                    (3,231148,-104,77,-271,274)]
    assert not norm_pairs(45607)
    assert norm_pairs(1996)==[(11,25),(32,18),(43,7)]
    assert norm_pairs(231148)==[(31,277),(400,154),(431,123)]
    for _,q,a,b,e,f in rows[1:]:
        pairs = norm_pairs(q)
        assert sorted((abs(u),abs(v)) for u,v in orbit(*pairs[0]))==pairs
        for c in (433,434,439,450):
            high = height((c+a,c+b,3*c+e,3*c+f))
            for u,v in pairs:
                assert high == 1+height((c-u,c+u,3*c-v,3*c+v))
        print('Affine four-row shell',q, 'input pairs',pairs,'output offsets',(a,b,e,f))
