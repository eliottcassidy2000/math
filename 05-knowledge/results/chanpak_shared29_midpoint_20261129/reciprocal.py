"""Exact midpoint inverse for reflection and reverse-complement constraints.

A positive integer x uses chronological bits from least to most significant.
The last bit is K. Extra trailing P's do not affect the midpoint.
"""
import argparse
from itertools import combinations, product
from math import isqrt

H, END, U, G = 162, 23, 299, 59
PERFECT = (1 << 60) * ((1 << 61) - 1)


def reverse(x, n):
    return int(f'{x:0{n}b}'[::-1], 2)


def evaluate(x):
    h, e, u = H, END, U
    while x:
        x, bit = divmod(x, 2)
        if bit:
            h, e, u = h-e+u, G, 2*u-G
        else:
            e, u = 0, 2*u
    return h


def possible_lengths(target):
    # For each K, u_i >= 2^i(U-G)+G, and e_i <= G.
    lo = max(1,(target-H+U-1)//U)
    hi = (target-H)//(U-G)
    return range(lo.bit_length(), hi.bit_length()+1) if hi>=lo else ()


def defect_offsets(n, mode, bound):
    power = 1<<n
    if mode == 1:
        base = (0,)
        steps = [(1<<i)-(1<<(n-1-i)) for i in range(n//2)]
    else:
        # Arbitrary central bit in odd length. Matched positions below count
        # errors only among the actual two-site mirror pairs.
        mid = 1<<(n//2)
        base = (power-1-mid,power-1+mid) if n%2 else (power-1,)
        steps = [(1<<i)+(1<<(n-1-i)) for i in range(n//2)]
    for k in range(min(n//2,bound)+1):
        for loc in combinations(steps,k):
            for signed in product(*[(a,-a) for a in loc]):
                off=sum(signed)
                for b in base:
                    yield b+off


def inverse(target,n,mode,offset):
    """Try all canonical x with reverse_n(x)=mode*x+offset.

    The sign in the quadratic changes with mode. Compute the integer just
    below its smaller increasing-branch root (within one), then allow for the
    entire proven digit correction and both possibilities for the first move.
    """
    power = 1<<n
    a = U*power - G*offset
    lo = max(power//2, -offset if mode==1 else offset-power+1)
    hi = min(power-1,power-1-offset if mode==1 else offset)
    if lo>hi:
        return ()
    z = (target-H)*power
    f_lo = lo*(a-mode*G*lo)
    f_hi = hi*(a-mode*G*hi)
    if z <= f_lo:
        center=lo
    elif z >= f_hi:
        center=hi
    else:
        disc=a*a-mode*4*G*z
        center=mode*(a-isqrt(disc))//(2*G)
    # On the physical interval every derivative is at least U-2G.
    radius=3 + (END + (3*G*((n+1)//2)+3)//4)//(U-2*G)
    out=[]
    for parity in (0,1):
        # x mod G plus its parity fix one class modulo 2G.
        residue=((target-H+END*parity)*pow(U,-1,G))%G
        if residue%2 != parity:
            residue+=G
        start=max(lo,center-radius)
        stop=min(hi,center+radius)
        start+=(residue-start)%(2*G)
        for x in range(start,stop+1,2*G):
            r=mode*x+offset
            if reverse(x,n)==r and evaluate(x)==target:
                out.append(x)
    return out


def solve(target,bound,emit=True):
    hits=set()
    for n in possible_lengths(target):
        for mode in (1,-1):
            checked=0
            for offset in defect_offsets(n,mode,bound):
                hits.update(inverse(target,n,mode,offset))
                checked+=1
            if emit:
                print('width',n,'reflection sign',mode,'offsets',checked,flush=True)
    return hits


def verify():
    # Cover all reflection types at small order and compare the inverse to
    # actual P/K evaluations for both endpoints of every constraint.
    for n in range(1,11):
        for x in range(1<<(n-1),1<<n):
            t=evaluate(x); r=reverse(x,n)
            assert n in possible_lengths(t)
            for mode in (1,-1):
                assert x in inverse(t,n,mode,r-mode*x)
            a=[(x&(x>>i)).bit_count() for i in range(n)]
            q=sum(a[i]<<(i-1) for i in range(1,n))+(a[1] if n>1 else 0)
            assert t == H-END*(x&1)+U*x-G*q
            corr=x*r-(1<<n)*q
            runs=(x&~(x<<1)).bit_count()
            assert 0 < 4*corr <= 3*runs*(1<<n)
    print('inverse control passed through width 10')


if __name__ == '__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--target',type=int,default=PERFECT)
    p.add_argument('--defects',type=int,default=3)
    args=p.parse_args()
    verify()
    print('hits',sorted(solve(args.target,args.defects)))
