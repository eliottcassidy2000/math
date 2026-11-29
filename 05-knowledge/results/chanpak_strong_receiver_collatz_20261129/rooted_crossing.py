"""An exact one-arc crossing for *rooted* Hamilton paths and for Hamilton cycles."""
from functools import cache
from itertools import combinations
import argparse

TAIL = (2,8,3,5)
TAIL_PORT = 1
TAIL_SWITCH = 2
TAIL_WEIGHTS = (1,1,2,3)
E = (1 << 60) * ((1 << 61)-1)


def spine(l):
    # Tail T after A_l. All prefix sites beat T apart from the last site losing to a.
    n=l+len(TAIL)
    old=(1<<len(TAIL))-1
    rows=[sum(1<<j for j in range(l) if j == i-1 or j>i+1) | (old<<l) for i in range(l)]
    rows.extend(r<<l for r in TAIL)
    if l:
        rows[l-1] ^= 1<<(l+TAIL_PORT)
        rows[l+TAIL_PORT] |= 1<<(l-1)
    assert len(rows) == n
    return rows


def weights(l):
    if l < 2:
        raise ValueError('two prefix vertices required')
    totals=[5,11,19]
    while len(totals)<=l:
        totals.append(sum(totals[-3:]))
    first=sum(TAIL_WEIGHTS)+sum(totals[:l-2])
    return (first,*reversed(totals[:l-1]),*TAIL_WEIGHTS)


def select(value):
    if value<1:
        raise ValueError('positive path count required')
    l=2
    while sum(weights(l))-2<value:
        l+=1
    w=weights(l)
    switch=l+TAIL_SWITCH
    left=value
    mask=0
    for i in sorted((i for i in range(len(w)) if i!=switch),key=lambda i:w[i],reverse=True):
        if w[i]<=left:
            mask|=1<<i
            left-=w[i]
    assert left==0
    return l,mask,switch


def tournament(l,mask):
    rows=spine(l)
    b=len(rows)
    # x=b has the sole outgoing arc to v=b+1. The outgoing mask of v on B is mask.
    result=[r | (1<<b) | (0 if mask&(1<<i) else 1<<(b+1)) for i,r in enumerate(rows)]
    return (*result,1<<(b+1),mask)


def all_starts(rows):
    n=len(rows)
    @cache
    def paths(mask,i):
        if mask==1<<i:
            return 1
        choices=mask & rows[i]
        total=0
        while choices:
            bit=choices & -choices
            total+=paths(mask^(1<<i),bit.bit_length()-1)
            choices-=bit
        return total
    return tuple(paths((1<<n)-1,i) for i in range(n))


def demonstrate(value):
    l,mask,v=select(value)
    w=weights(l)
    second=mask|(1<<v)
    z=lambda m:sum(k for i,k in enumerate(w) if m&(1<<i))
    assert (z(mask),z(second))==(value,value+2)
    a,b=tournament(l,mask),tournament(l,second)
    changed=[(i,j) for i,j in combinations(range(len(a)),2) if ((a[i]^b[i])>>j)&1]
    assert changed==[(v,len(a)-1)]
    return l,mask,changed,z(mask),z(second)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('value',nargs='?',type=int,default=E-1)
    args=parser.parse_args()
    for l in range(2,8):
        assert all_starts(spine(l))==weights(l)
    for k in (1,7,21,61,169):
        l,m,v=select(k)
        assert all_starts(tournament(l,m))[-2]==k
        assert all_starts(tournament(l,m|(1<<v)))[-2]==k+2
    l,mask,edge,lower,upper=demonstrate(args.value)
    print('prefix',l,'order',l+6,'root',l+4,'contact mask (hex)',hex(mask),'flipped edge',edge)
    print('rooted paths and cycles',lower,upper)
