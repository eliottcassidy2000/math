"""Endpoint stencils for uniform odd-conductor cancellation on a balanced word."""
from functools import reduce
from itertools import product

from chan_pak_eight_vertex_area import ext, total, prefix_vectors, area
from chan_pak_guarded_height_windows import D, start
from chan_pak_terminal_scale_dichotomy import diagonal

AREA = prefix_vectors()[0]
DIAG = start(D[0])
EMPTY = tuple([1]+[0]*11)*2


def coeff(row, n, x, y):
    """Squarefree coefficient of x_I y_J from a prefix state."""
    d = row
    xs, ys = set(x), set(y)
    assert not xs & ys
    for j in range(1, n+1):
        letter = 2*(j in xs)+(j in ys)
        z = ext(d, 0)
        if letter:
            d = tuple(t-a for t,a in zip(ext(d, letter),z))
        else:
            d = z
    return total(d)


def sites(p):
    # Entries (first-row pair, second first-row pair, singleton,
    # second-row pair) in local coordinates starting at one.
    u = p-1
    return (3+u, 3+6*u), (3, 3+5*u), 3+2*u, (4+2*u, 4+3*u)


def check():
    for row,h,a,b in [(AREA,105,2214,210),(DIAG,365,774,2996)]:
        assert row[0]+row[6]==h
        assert [sum(row[i+j] for i in (2,4,8,10)) for j in (0,12)]==[a,b]
    # Z^2 = Z^4 mod 3. No other bit need be fixed after taking
    # the degree-two coefficient because the cubic vanishes.
    for i in range(24):
        v = tuple(int(i==j) for j in range(24))
        z = reduce(ext,(0,0),v)
        assert all((a-b)%3==0 for a,b in zip(z,reduce(ext,(0,0),z)))
    for left,right in product((2,3),repeat=2):
        for gap in (1,3,4):
            i = left+1
            assert coeff(AREA,i+gap+right,(),(i,i+gap))%3 == (1 if gap in (1,4) else 2)
    print('Area y-y coefficients mod 3 and the zero period verified')
    # Independent mixed differences, with guards on each side.
    for p in (3,5,7,11,73):
        u,v,k,t = sites(p)
        n = max(u)+2
        for row,tag in ((EMPTY,'quartic'),(AREA,'area cubic'),(DIAG,'diagonal cubic')):
            if row==EMPTY:
                value = sum((-1)**(i+j+l)*coeff(row,n,(u[i],v[j]),(t[l],k))
                            for i,j,l in product(range(2),repeat=3))
                assert value%p==(2 if p==3 else 1)
            elif (row==AREA and p in (5,7)) or (row==DIAG and p in (5,73)):
                value = sum((-1)**(i+l)*coeff(row,n,(u[i],),(t[l],k))
                            for i,l in product(range(2),repeat=2))
                assert value%p==(2214 if row==AREA else 774)*pow(2,u[0]-1,p)%p
            else:
                continue
            print(tag,p,value%p)
    # A finite short-width profile of realized residues. It gives no
    # explicit lower threshold for the asymptotic theorem.
    for row,fn in ((AREA,area),(DIAG,diagonal)):
        for n in (5,6,7):
            readings = [total(reduce(ext,(0,)*4+w+(0,0,1,0),row))
                        for w in product(range(4),repeat=n) if fn(w)==0]
            print(fn.__name__,n,len(readings),{p:len(set(t%p for t in readings))
                                             for p in (3,5,7,9,23,35,61,73,105)})


if __name__=='__main__':
    check()
