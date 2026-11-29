"""Rooted Fibonacci flank bank and bit-reversal inverse for the marked 29 arc."""
from collections import Counter
from functools import cache
from itertools import combinations
from pathlib import Path
import sys

BASE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(BASE / "chanpak_movable_exact_windows_20261114"))
from replay_independent import attach, g, paths


@cache
def strong(n):
    """Rows in the unique Hamilton path order, root last."""
    if n == 1:
        return [(0,)]
    result = []
    for m in range(1, n):
        a = n-m-1
        if not a and m == 1:
            continue
        for core in strong(m):
            for bits in range(1 << max(0,a-1)):
                prefix = [(1 << (n-1))-(1 << (i+1)) for i in range(a)]
                interior = [row << a for row in core]
                interior[-1] |= 1 << (n-1)
                # The new vertex beats the first prefix site and may beat
                # each later one. Every core site except its root is beaten.
                beats = ((bits << 1) | 1) if a else 0
                for i in range(a):
                    if not (beats >> i) & 1:
                        prefix[i] |= 1 << (n-1)
                beats |= ((1 << (m-1))-1) << a
                result.append(tuple(prefix + interior + [beats]))
    return result


def flank(rows):
    n = len(rows)
    full = (1 << n)-1
    v = n-1
    end = paths(rows)
    start = paths(tuple(full ^ r ^ (1 << i) for i,r in enumerate(rows)))
    height = [sum(word) for word in end]
    height[0] = 1
    h = height[-1]
    assert end[-1][v] == 1
    f = sum(height[A]*height[full^A] for A in range(full+1))
    q = sum(end[A][v]*height[full^A] for A in range(full+1))
    p = sum(start[A][v]*height[full^A] for A in range(full+1))
    s = start[-1][v]
    assert (f-(-1)**n*h)%3==0 and (p+(-1)**n*q)%3==0
    return 31*f + 29*(h+q-s)-31*p-10, 29*h, 31*f+29*q, 29*s


def center(chart,x):
    c,h,q,t = chart
    return c+h*(g(x)-1)+q*x+t*(x&1)


def reverse_complement(s,k):
    return ((1 << k)-1) ^ int(f'{s:0{k}b}'[::-1],2) if k else 0


def prefixes(lo,hi,runs):
    if runs is None:
        yield from range(lo,hi+1)
        return
    if lo == 0:
        yield 0
    for length in range(max(1,lo.bit_length()),hi.bit_length()+1):
        # A run of initial ones. Each subsequent transition toggles a suffix.
        for cuts in range(min(runs,length)):
            for flips in combinations(range(1,length),cuts):
                a=(1 << length)-1
                for i in flips:
                    a ^= (1 << i)-1
                if lo <= a <= hi:
                    yield a


def solve(target,chart,runs=4,closest=None):
    """All solutions in the selected cylinder bank, including arbitrary k-bit tails."""
    c,h,q,t=chart
    if target<c:
        return 0,0,[]
    lo=max(0,-((c+t-target)//(h+q)))
    hi=(target-c)//q
    if lo>hi:
        return 0,0,[]
    k=0
    while (q+h)*((1 << (k+1))-1)+h+t < h*(lo >> (k+1)):
        k+=1
    hits=[]
    count=0
    for a in prefixes(lo >> k,hi >> k,runs):
        count+=1
        if k:
            rhs=target-c-q*(a<<k)-h*(g(a)-1)
            r=rhs//(h*a)
            if closest is not None:
                for near in (r-1,r,r+1):
                    if 0 <= near < (1<<k):
                        probe=(a << k)|reverse_complement(near,k)
                        err=center(chart,probe)-target
                        if abs(err)<closest[0]:
                            closest[:]=[abs(err),err,chart,probe]
            if not 0 <= r < (1<<k):
                continue
            s=reverse_complement(r,k)
            x=(a << k)|s
        else:
            x=a
        if center(chart,x)==target:
            hits.append(x)
    return k,count,hits


def check_literal():
    cores=((46,12,56,48,35,2),(46,12,56,16,35,10))
    for n in (1,3,4):
        w=strong(n)[0]
        chart=flank(w)
        for x in (0,1,3):
            counts=[]
            for r in cores:
                order=n+len(r)
                full=(1<<order)-1
                joined=tuple(row | (full ^ ((1<<n)-1)) for row in w)+tuple(row<<n for row in r)
                mask=((1<<(n-1))-1)|(62<<n)
                actual=attach(joined,mask,x.bit_length(),0,x,0)
                counts.append(sum(paths(actual)[-1]))
            m=center(chart,x)
            assert counts==[m+1,m-1]


def check_second_arcs():
    data=(
        ((62,28,24,16,32,78,31),(62,28,8,16,36,78,31),
         (14036,783,18267,261),186),
        ((126,28,56,48,32,66,158,63),(126,28,24,48,32,70,158,63),
         (48670,2059,63315,667),372),
    )
    for a,b,expected,shift in data:
        assert sum((x^y).bit_count() for x,y in zip(a,b))==2
        assert flank(a)==expected and flank(b)==(expected[0]+shift,*expected[1:])
    print('physical receiver shifts',[row[-1] for row in data])


def main():
    check_literal()
    check_second_arcs()
    collisions=[]
    targets={p:(1<<(p-1))*((1<<p)-1) for p in (5,7,13,17,19,31,61)}
    bank={}
    for n in range(1,10):
        for w in strong(n):
            chart=flank(w)
            if chart in bank:
                collisions.append((chart,bank[chart],w))
            bank.setdefault(chart,w)
        print(n,len(strong(n)),'cumulative charts',len(bank),flush=True)
    assert len(collisions)==1 and len(bank)==609
    print('complete chart collisions',collisions,flush=True)
    for p,target in targets.items():
        near=[target]
        count=0
        widths=Counter()
        found=[]
        for chart,w in bank.items():
            k,tested,hits=solve(target,chart,runs=None if p<=19 else 4,
                                closest=near if p==61 else None)
            count+=tested
            if tested:
                widths[k]+=tested
            found.extend((w,x) for x in hits)
        print('p',p,'tested high prefixes',count,'suffix width range',
              (min(widths),max(widths)) if widths else (), 'hits',found,flush=True)
        if p==61 and len(near)>1:
            _,diff,chart,x=near
            print('explicit nearby center, signed error',diff,'core',bank[chart],'x',x,flush=True)


if __name__ == '__main__':
    main()
