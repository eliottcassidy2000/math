"""Guarded ternary address windows with exact successor gain."""
from functools import reduce
from itertools import product
from chan_pak_terminal_scale_dichotomy import D, diagonal
from chan_pak_two_apex_prefix_transport import resp, ext, stats, total

C = 4842
B = 8270


def start(r):
    rev = sum((1-((r[i] >> j)&1)) << k for k,(i,j) in enumerate(
        (i,j) for i in range(8) for j in range(i+1,8)))
    t = stats(8,rev)
    return ext(resp(t,128,18)+resp(t,18,128),0)


def tail(target,n,r):
    """Return chain order. A zero loss digit is the letter 1."""
    if not (1<=r and 2*r+2<=n and C*3**(n-1)<=target<=C*3**n):
        raise ValueError((target,n,r))
    rem = target
    scale = C*3**n
    v = []
    for i in range(r):
        loss = int(3*rem>=scale)
        assert loss or i
        v.append(1-loss)
        rem = 3*rem-loss*scale
        scale *= 2
        assert 0<=rem<=scale
    return tuple(reversed(v))


def boards(prefix,target,n,r,w):
    assert len(w)==n-2*r-2 and not diagonal(w)
    word = (0,)*(r+1)+tuple(w)+(0,)+tail(target,n,r)
    lo,hi = [total(reduce(ext,word,v)) for v in prefix]
    assert hi==lo+2
    assert abs(lo-target)<=(2*C+B)*2**r*3**(n-r)
    return lo,hi


def main():
    prefix = [start(r) for r in D]
    for v in prefix:
        active = sum(x for j,x in enumerate(v) if j%12 in (3,5,9,11))
        assert (active,sum(v)-active)==(C,B)
    for k in range(6):
        n,r = k+8,3
        for target in (C*3**(n-1),2*C*3**(n-1),C*3**n):
            for w in product(range(4),repeat=k):
                if not diagonal(w):
                    boards(prefix,target,n,r,w)
    for target in (10**12+39,10**30+57,10**60+21):
        n = 0
        while C*3**n<target:
            n += 1
        r = (n-2)//2
        lo,hi = boards(prefix,target,n,r,(0,)*(n-2*r-2))
        print('N, r, target, lower, error',n,r,target,lo,lo-target)
    n,r = 48,17
    k = n-2*r-2
    target = 2*C*3**(n-1)+1
    for u in ((0,)*k,(1,0)*(k//2),(1,1,0,0)*(k//4)):
        readings = []
        for v in product(range(2),repeat=k):
            w = tuple(2*a+b for a,b in zip(u,v))
            if not diagonal(w):
                readings.append(boards(prefix,target,n,r,w)[0])
        print('First row, words, distinct lower heights',u,len(readings),len(set(readings)))


if __name__ == '__main__':
    main()
