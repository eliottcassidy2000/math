"""One-scalar inverse for a long leading field with both rows free at the far end."""
from functools import lru_cache
from itertools import product
from math import gcd

from chan_pak_two_apex_23_61 import transfer
from chan_pak_spliced_independent_apices import covers

B = covers()


def invert_cost(u):
    t = y = 0
    for bit in bin(u)[2:]:
        if bit == '0':
            y += t+(t&1)
        t = 2*t+int(bit)
    return y


def height(w):
    return sum(a*b for a,b in zip(transfer(w)[1:], B))


def b_signature(w):
    v = tuple(i&1 for i in w)
    size = len(v)
    x = sum(q << (size-i-1) for i,q in enumerate(v))
    z = sum(q << i for i,q in enumerate(v))
    q = sum((2**(j-i-1)+(j==i+1))*v[i]*v[j]
            for j in range(size) for i in range(j))
    return B[0]*(1-q)+B[1]*x, (B[1]<<size)-B[0]*z


def profile(w):
    d = b_signature(w)[0]
    h0 = height(w)
    slope = (height((2,0)+w)-h0)//2-d
    return h0,d,slope


def inverse(target, coeff, length):
    h0,h,L = coeff
    g = gcd(h,L)
    q = h//g
    assert 2**(length-1)<=q
    if (target-h0)%g:
        return None
    u = ((target-h0)//g)*pow(L//g,-1,q)%q
    if u%2:
        u += q
    if u.bit_length()==length and h0+L*u+h*invert_cost(u)==target:
        return u
    return None


def check():
    count = 0
    for n in range(4):
        for w in product(range(4),repeat=n):
            d0,l0 = b_signature(w)
            for s in range(2,5):
                y = (1,)+(0,)*(s-1)+w
                d,l = b_signature(y)
                assert d == d0+(l0 << (s-1))
                assert l == (l0<<s)-B[0]
                assert (2*d0+B[0])%gcd(d,l)==0
                for r in range(3,6):
                    x = (1,)+(0,)*(r-1)+y
                    h0,h,L = profile(x)
                    assert h == d+(l << (r-1))
                    for j in range(2,r):
                        xp = x[:j-1]+(2,)+x[j:]
                        dp = (d << (j-1)) + (l << (r-j+1))*3**(j-2)
                        assert L-profile(xp)[2]==dp
                    u=10
                    target=height((2,0,2,0)+x)
                    assert target == h0+u*L+h*invert_cost(u)
                    if h//gcd(h,L) >= 8:
                        assert inverse(target,(h0,h,L),4)==u
                    count+=1
    print("Suffix and double-guard identities",count)


def example():
    # Deterministic suffix of length 128, no primality assumption.
    w = tuple((23*i+(i*i>>3)+61)%4 for i in range(128))
    s,r = 12,8
    x=(1,)+(0,)*(r-1)+(1,)+(0,)*(s-1)+w
    h0,h,L=profile(x)
    g=gcd(h,L)
    width=(h//g).bit_length()
    u=(1<<(width-1))+2*61
    actual=height(tuple(2*int(i) for i in bin(u)[2:])+x)
    assert inverse(actual,(h0,h,L),width)==u
    assert inverse(7*actual,tuple(t*7 for t in (h0,h,L)),width)==u
    print("Suffix, first guard, second guard, prefix, gcd",len(w),s,r,width,g)


if __name__ == '__main__':
    check()
    example()
