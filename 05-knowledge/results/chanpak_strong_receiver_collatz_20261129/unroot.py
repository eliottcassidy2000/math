"""Unrestricted Hamilton paths in the rooted-crossing spine with one marked tail arc."""
from collections import defaultdict
from functools import cache
from itertools import permutations

from rooted_crossing import E, TAIL, TAIL_PORT, all_starts, select, tournament


def plus(a,b):
    return tuple(x+y for x,y in zip(a,b))


def times(r,s):  # both blocks nonempty and concatenated in this order
    return r[0]*s[0],r[1]*s[0],r[0]*s[2]


@cache
def comp(n,left_one,last_one):
    """Count legal remaining parts, optionally requiring the last part to have length one."""
    if not n:
        return int(not last_one or left_one)
    ans=0
    for j in range(1,n+1):
        if j==1 and left_one:
            continue
        ans+=comp(n-j,j==1,last_one)
    return ans


def unrestricted(l,mask,*,tail_rows=TAIL,tail_port=TAIL_PORT):
    tail_size=len(tail_rows)
    tail_full=(1<<tail_size)-1

    def marked(i):
        return (mask>>i)&1

    @cache
    def run(a,n,only_end_high=False):
        # Relative position of first point is first descending-run size minus one.
        # Last position is n minus final descending-run size.
        if not n:
            return 1,0,0
        h=start=end=0
        for j in range(1,n+1):
            count=comp(n-j,j==1,only_end_high)
            h+=count
            start+=marked(a+j-1)*count
            if not only_end_high:
                end+=(1-marked(a+n-j))*count   # first/last sizes equidistributed
        if only_end_high:
            end=(1-marked(a+n-1))*h
        return h,start,end

    @cache
    def tail(U,first=-1,last=-1):
        if not U:
            return 1,0,0
        h=s=e=0
        for p in permutations(i for i in range(tail_size) if U>>i&1):
            if first>=0 and p[0]!=first or last>=0 and p[-1]!=last:
                continue
            if all(tail_rows[i]>>j&1 for i,j in zip(p,p[1:])):
                h+=1
                s+=marked(l+p[0])
                e+=1-marked(l+p[-1])
        return h,s,e

    @cache
    def terminal(k,U):
        a=l-k
        if not U:
            return run(a,k)
        total=times(run(a,k),tail(U))
        bit=1<<tail_port
        if not U & bit:
            return total
        forbidden=times(run(a,k,True),tail(U,first=tail_port))
        total=tuple(x-y for x,y in zip(total,forbidden))
        for j in range(1,k+1):
            # j terminal spine vertices descend from l-1 after the back arc.
            desc=(1,marked(l-1),1-marked(l-j))
            for U1 in range(tail_full+1):
                if U1 & ~U or not U1 & bit:
                    continue
                q=tail(U1,last=tail_port)
                if k>j:
                    q=times(run(a,k-j),q)
                q=times(q,desc)
                if U^U1:
                    q=times(q,tail(U^U1))
                total=plus(total,q)
        return total

    # prefix factors are (start-restricted red × all blue, red × end-restricted blue).
    # Red is required to be nonempty only when the two colors have been completed.
    prefix=[defaultdict(lambda:(0,0)) for _ in range(l+1)]
    prefix[0][(-1,False)]=(1,1)
    ans=terminal(l,tail_full)[0]
    for i in range(l):
        for (prev,seen_red),(h,e) in prefix[i].items():
            for red in (0,1):
                if red==prev:
                    continue
                for stop in range(i+1,l):
                    v=run(i,stop-i)
                    if red:
                        factor=v[0] if seen_red else v[1]
                        new=(factor*h,factor*e)
                    else:
                        new=(v[0]*h,v[2]*h)
                    key=(red,seen_red or red)
                    prefix[stop][key]=plus(prefix[stop][key],new)
                for u in range(tail_full+1):  # tail subset of the red color
                    if red:
                        v=terminal(l-i,u)
                        factor=v[0] if seen_red else v[1]
                        if tail_full^u:
                            t=tail(tail_full^u)
                            ans+=factor*h*(t[0]+t[2])
                        else:
                            ans+=factor*(h+e)
                    elif seen_red or u:
                        v=terminal(l-i,tail_full^u)
                        t=tail(u)
                        factor=t[0] if seen_red else t[1]
                        ans+=(v[0]+v[2])*h*factor
    return ans


if __name__=='__main__':
    for l in range(2,7):
        n=l+4
        for mask in {0,(1<<n)-1,1<<l,2<<l,0x56&((1<<n)-1),0xb3&((1<<n)-1)}:
            direct=sum(all_starts(tournament(l,mask)))
            fast=unrestricted(l,mask)
            assert fast==direct,(l,mask,direct,fast)
    l,m,s=select(E-1)
    vals=unrestricted(l,m),unrestricted(l,m|(1<<s))
    print('prefix, marked site:',l,s)
    print('unrestricted',*vals,'signed gain',vals[1]-vals[0])
