"""Exact inverse for both independent physical arc gains and absolute midpoint."""
from reciprocal import H, END, U, G, PERFECT, evaluate, reverse


def second_gain(x,i):
    """Change in the flat midpoint when its zero bit i becomes one."""
    assert not (x>>i)&1
    p=x% (1<<i); y=x>>(i+1)
    v=reverse(p,i) if i else 0
    return (U<<i) - (END if not i else 0) - G*(v+(v&1)+y+(y&1))


def find(target,d):
    """All binary addresses x with mean target and zero-to-one change d."""
    result=[]
    for i in range(max(0,(target+d-H)//(U-G)).bit_length()):
        scale=1<<i
        num=U*scale - (END if i==0 else 0)-d
        if num<0 or num%(2*G): continue
        K=num//G
        upper=min(scale-1,K)
        f=lambda v: 2*(U*scale-G*v)*(K-v)
        min_f=target-H-U*scale
        max_f=target-H+4*U*scale+G*K
        # f decreases, so locate the first allowable v by binary search.
        lo,hi=0,upper+1
        while lo<hi:
            mid=(lo+hi)//2
            if f(mid)>max_f: lo=mid+1
            else: hi=mid
        v=lo
        while v<=upper and f(v)>=min_f:
            p=reverse(v,i) if i else 0
            for eps in (0,1):
                y=K-v-(v&1)-eps
                if y<0: continue
                x=p+(y<<(i+1))
                if evaluate(x)==target:
                    assert second_gain(x,i)==d and evaluate(x+scale)==target+d
                    result.append((i,x))
            v+=1
    return result


def sharp_family(i,d):
    """A zero prefix and the even representative of the required suffix."""
    rem=(U<<i)-(END if not i else 0)-d
    if rem<0 or rem%(2*G): return None
    return (rem//G)<<(i+1)


def min_gain(n):
    """Least absolute contact change among base words of width n with bit i=0 or 1.
    The two widths can differ when the changed bit is leading."""
    winners=[]
    for i in range(n):
        L=n-1-i
        # Left sum rev_i(p)+parity ranges over even 0..2^i.
        leftmax=(1<<i) if i else 0
        # Right sum y+parity for a suffix whose top bit is one.
        if L:
            low=2 if L==1 else 1<<(L-1)
            high=1<<L
        else:
            low=high=0
        high+=leftmax
        c=(U<<i) - (END if i==0 else 0)
        vals={min(high,max(low,2*(c//(2*G)+a))) for a in (0,1)}
        winners.extend((abs(c-G*q),i,c-G*q) for q in vals)
    return min(winners)


def check():
    for n in range(1,9):
        groups={}
        for w in range(1<<(n-1),1<<n):
            for i in range(n):
                x=w&~(1<<i)
                d=evaluate(x+(1<<i))-evaluate(x)
                assert second_gain(x,i)==d
                groups.setdefault((evaluate(x),d),set()).add((i,x))
        for key,vs in groups.items(): assert vs<=set(find(*key))
        least=min(abs(d) for _,d in groups)
        assert min_gain(n)[0]==least


if __name__=='__main__':
    check()
    for n in (113,114): print('sharp minimum at width',n,min_gain(n))
    for i,d in [(28,-2),(55,30),(57,2)]:
        x=sharp_family(i,d)
        print('two-arc calibration',i,x,evaluate(x),d)
        assert (i,x) in find(evaluate(x),d)
    cases=(2,4,30,62,116,186,372,844710)
    for d in cases:
        print('E61 and signed adjustment',d, [find(PERFECT,a) for a in (-d,d)])
    for e in (2,3,5,7,13,17,19,31,61):
        t=(1<<(e-1))*((1<<e)-1)
        print('perfect midpoint and auxiliary unit',e, find(t,2)+find(t,-2))
