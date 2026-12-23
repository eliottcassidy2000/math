"""Exact six-component inverse examples. Run beside chan_pak_adaptive_gap.py."""
from collections import defaultdict
from itertools import permutations, product

from chan_pak_adaptive_gap import profile, concat, chain

A = (38, 60, 24, 49, 33, 4)
B = (54, 44, 24, 49, 34, 4)
C = (54, 44, 56, 17, 34, 8)
D = (42, 28, 57, 48, 33, 2)
BOARDS = (A, B, C, D)
TWINS = ((A,24), (B,18))
SIDES = ((C,26), (D,19))
STOPS = ((B,1), (D,2), (C,16), (D,0), (B,52), (B,52), (B,4), (D,20))


def canonical(a):
    """Lex minimum after sorting scores, with all permutations in ties."""
    levels = defaultdict(list)
    for i,row in enumerate(a):
        levels[row.bit_count()].append(i)
    def renumber(order):
        return tuple(sum(((a[i] >> j) & 1) << b for b,j in enumerate(order))
                     for i in order)
    return min(renumber(sum(x, ())) for x in product(
        *(permutations(levels[k]) for k in sorted(levels))))


def strong(a):
    full = (1 << len(a))-1
    for i in range(len(a)):
        s = 1 << i
        for _ in a:
            for j,row in enumerate(a):
                if s >> j & 1:
                    s |= row
        if s != full:
            return False
    return True


def components():
    reps = {()}
    for n,total in enumerate((1,1,2,4,12,56),1):
        reps = {canonical(tuple(row | ((m>>j&1)<<(n-1)) for j,row in enumerate(a))
                          + (((1<<(n-1))-1)^m,))
                for a in reps for m in range(1<<(n-1))}
        assert len(reps) == total
        for a in reps:
            if strong(a):
                yield a, profile(a,0)[:2]


def classify():
    smooth = [(a,k) for a,k in components() if 29**6 % k[0] == 0]
    assert sorted(k for a,k in smooth) == [(1,2)]+[(29,320)]*4
    assert {a for a,k in smooth if k[0]==29} == {canonical(a) for a in BOARDS}
    digits = defaultdict(set)
    for a,m in product(BOARDS,range(64)):
        g,f,p,q,s,t,e = profile(a,m)
        digits[p,q].add((s,t,e,m.bit_count()))
    assert len(digits) == 240
    assert {k:v for k,v in digits.items() if len(v)>1} == {
        (93,198): {(9,20,18,2),(9,20,22,2)},
        (198,93): {(20,9,112,4),(20,9,116,4)},
        (129,162): {(11,16,34,3),(13,18,34,3)},
        (162,129): {(16,11,62,3),(18,13,62,3)}}
    print('All six-vertex boards. Distinct digit pairs', len(digits))


def height(p):
    return p[0]+p[2]-p[4]-p[6]


def bridge(bits):
    u = [profile(*x) for x in STOPS]
    v = [profile(*x) for x in SIDES]
    return concat([item for i,b in enumerate(bits) for item in (u[i],v[b])] + [u[-1]])


def check_bridge():
    b0 = bridge([0]*7)
    st = [profile(*x)[4:6] for x in STOPS]
    steps = [s+t-29 for (s,_),(_,t) in zip(st,st[1:])]
    assert steps == [-1,-2,4,-8,13,19,-10]
    assert all(m.bit_count()<=3 for a,m in TWINS+SIDES+STOPS)
    unit = 2*29**13
    values = set()
    for z in product(range(2),repeat=7):
        b = bridge(z)
        k = sum(x*y for x,y in zip(z,steps))
        assert b[:6]==b0[:6] and height(b)-height(b0)==unit*k
        values.add(k)
    assert values == set(range(-21,37))
    assert [profile(*x)[2:] for x in TWINS] == [(93,198,9,20,18),(93,198,9,20,22)]
    # Verify context independence and the 58-step tiling, including chain separators.
    vals = set()
    ref = None
    for z in product(range(2),repeat=7):
        b = bridge(z)
        for i,j in product(range(2),repeat=2):
            h = concat([chain(5,3),profile(*TWINS[i]),chain(0,3),b,
                        chain(3,3),profile(*TWINS[j]),chain(0,1)])
            if ref is None:
                ref=h[:6]
            assert h[:6]==ref
            vals.add(height(h))
    assert sorted(vals) == [min(vals)+2*29**15*i for i in range(174)]
    print('Bridge steps',steps,'with two other sixes:',len(vals),'heights')


def runs_step(a,b,w):
    return a|b, {x+5*w-2 for x in a}|{x+5*w for x in b}


def block(a,b):
    for w in (-1,1,1,-1):
        a,b=runs_step(a,b,w)
    return a,b


def strip(lo,hi,l,r):
    return set(range(lo,hi+1)) - {lo+i for i in l} - {hi-i for i in r}


def boundary(k):
    return (strip(-12*k+5,8*k,[1,2,4,6,9,14],[1,2,3,4,6,7,9,11,14,19]),
            strip(-12*k-2,8*k-5,[1,2,3,4,6,9,11,14],[1,2,3,4,6,9,11,14]))


def runs():
    for w,b in product((0,1),repeat=2):
        board,m=SIDES[b^w]
        p=profile(board,m^(63*w))
        assert p[2:]==(129+33*w,162-33*w,11+5*w+2*b,16-5*w+2*b,34+28*w)
    a,b={0},set()
    for k in range(1,9):
        a,b=block(a,b)
        if k>=3:
            assert (a,b)==boundary(k)
            assert a|b==strip(-12*k-2,8*k,[1,2,3,4,6,9,11],[1,2,3,4,6,7,9,11,14,19])
    for k in (1,2):
        w=[0,1,1,0]*k+[0,1]
        def bundle(z):
            seq=[]
            for u,t in zip(w,z):
                out,m=SIDES[t^u]
                seq.append(profile(out,m^(63*u)))
            return concat(seq)
        initial = bundle([0]*len(w))
        for x in product(range(2),repeat=4*k):
            z=(0,*x,0)
            coef=sum(5*(w[i-1]-w[i+1])*z[i]-2*z[i]*(1-z[i-1]) for i in range(1,len(w)-1))
            y=bundle(z)
            assert y[:6]==initial[:6]
            assert height(y)-height(initial)==coef*2*29**(len(w)-2)
    print('Interacting switches and fringe induction OK')


if __name__=='__main__':
    classify()
    check_bridge()
    runs()
