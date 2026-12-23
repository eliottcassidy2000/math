"""Exact carry transducers, mixed differences and four ordinary tournaments."""
from itertools import combinations, product
from functools import reduce
from operator import xor

from chan_pak_spliced_independent_apices import slots
from chan_pak_two_apex_23_61 import transfer

LOW = (198,32,34,135,15,217,30,86)
HIGH = (134,12,168,113,39,131,183,26)
P = (3,0)
Q = (1,1)


def digit(a):
    return 2*(a & 1)-(a >> 1)


def value(w):
    return sum(digit(a)*2**i*3**(len(w)-i-1) for i,a in enumerate(w))


def address(x,n):
    assert 1-2**n <= x < 3**n
    out = []
    for j in range(n,0,-1):
        place = 2**(j-1)
        d = (x*place) % 3
        if d == 2 and x < 0:
            d = -1
        out.append((0,3,1,2)[d])
        x = (x-d*place)//3
        assert 1-place <= x < 3**(j-1)
    return tuple(reversed(out))


def automaton(mask):
    # State is (last constrained bits, set of possible smaller competitors).
    def step(state,a):
        last,options = state
        if last & a & mask:
            return None
        new = set()
        for label,c in [(last,0),*options]:
            for b in range(4):
                if label & b & mask:
                    continue
                if (label,c) == (last,0) and b >= a:
                    continue
                k = 3*c+digit(b)-digit(a)
                if k in (-2,0,2):
                    if k == 0 and (b & mask) & ~a == 0:
                        return None
                    new.add((b & mask,k//2))
        return a & mask,frozenset(new)

    states = [(0,frozenset())]
    edges = []
    for s in states:
        row = []
        for a in range(4):
            t = step(s,a)
            if t is not None:
                if t not in states:
                    states.append(t)
                row.append(states.index(t))
        edges.append(row)
    return edges,[int(all(c != 0 for _,c in y)) for _,y in states]


def check_counts():
    # Exact rational generating series via Cayley-Hamilton. Check more
    # terms than the combined recurrence orders, without fitted data.
    recurrences = [
        ([1,-1],[1,-5,6]),
        ([1,2,-3,-2],[1,-2,-5,6,4]),
        ([1,1,-2],[1,-3,-1,4]),
        ([1,2,-2],[1,-2,-2,2])
    ]
    for mask,(num,den) in enumerate(recurrences):
        e,f = automaton(mask)
        counts = []
        for i in range(8+len(e)+len(den)+len(num)):
            counts.append(f[0])
            assert sum(x*y for x,y in zip(den,counts[::-1])) == (num[i] if i<len(num) else 0)
            f = [sum(f[j] for j in out) for out in e]
        for i in range(8):
            ss = {value(w) for w in product(range(4),repeat=i)
                  if all(not (a&b&mask) for a,b in zip(w,w[1:]))}
            assert len(ss) == counts[i]
            if mask and i>=2:
                assert all((x-5*2**(i-2))%9 for x in ss)
        print("mask",mask,"states",len(e),"distinct",counts[:8])


def nim(w):
    return tuple((sum(bool(x&bit) for x in w),reduce(xor,(i for i,x in enumerate(w,1) if x&bit),0))
                 for bit in (2,1))


def height(w,k):
    return sum(x*y for x,y in zip(transfer(w)[1:],k))


def check_interval():
    lo,hi = slots(LOW),slots(HIGH)
    assert (lo,hi) == ((345,5640,44505),(345,5640,45225))
    for n in range(1,10):
        for x in range(1-2**n,3**n):
            assert value(address(x,n)) == x
    for n in range(6):
        for w in product(range(4),repeat=n):
            h = [height(s+w,k) for s in (P,Q) for k in (hi,lo)]
            assert h[0]-h[1]-h[2]+h[3] == 1440*value(w)
    for x in (23,61,161,427,10**100+3):
        n = 1
        while x>=3**n:
            n += 1
        w = address(x,n)
        h = [height(s+w,k) for s in (P,Q) for k in (hi,lo)]
        assert h[0]-h[1]-h[2]+h[3] == 1440*x
        if n<10:
            print(x,''.join(map(str,w)),h)
    block = ((0,1,0,0),(1,2,0,0))
    family = [sum((block[int(i in q)] for i in range(4)),()) for q in combinations(range(4),2)]
    print("six addresses, profiles",len(set((value(w),nim(w)) for w in family)))
    for q in combinations(range(4),2):
        a = sum((block[int(i in q)] for i in range(4)),())
        b = sum((block[int(i not in q)] for i in range(4)),())
        assert value(a)==value(b) and nim(a)==nim(b)
        assert all(not (i&j) for i,j in zip(a,a[1:]))


if __name__ == "__main__":
    check_counts()
    check_interval()
