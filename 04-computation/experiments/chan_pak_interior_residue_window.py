"""Interpose residue swaps before the digits fixing the ternary scale."""
from functools import reduce
from math import gcd
from chan_pak_area_residue_pulses import prep
from chan_pak_eight_vertex_area import area, prefix_vectors
from chan_pak_two_apex_prefix_transport import total, ext

C = 3252
P = prefix_vectors()


def period(m):
    assert m>1 and gcd(m,6)==1
    l = 6
    while pow(2,l,m)!=1 or pow(3,l,m)!=1:
        l += 1
    return l


def address(target,n,r):
    assert C*3**(n-1)<=target<=C*3**n
    rem,scale = target,C*3**n
    v = []
    for _ in range(r):
        loss = int(3*rem>=scale)
        v.append(1-loss)
        rem,scale = 3*rem-loss*scale,2*scale
        assert 0<=rem<=scale
    return tuple(reversed(v))


def block(l,j):
    return (0,)*(l+j)+(1,)+(0,)*(l-j-1)


def program(w,r,m,addr,z,full=False):
    assert not area(w)
    l = period(m)
    t = (-r)%l
    left = (0,)*(r+1)+tuple(w)+(0,)*(l-t)
    head = left+prep(left,m)
    n = len(head)+8*l*m+t+r
    target = (C*3**(n-1)*addr[0])//addr[1]
    tail = (0,)*t+address(target,n,r)

    def listing(a,b):
        return tuple(x for j,count in ((1,a),(2,b))
                     for i in range(m)
                     for k in ((0,j) if i<count else (j,0))
                     for x in block(l,k))

    def small(v,x):
        return tuple(y%m for y in ext(v,x))
    initial = reduce(small,head,P[0])
    p = sum(initial[i] for i in (2,4,8,10))
    hmr = 105-initial[8]-initial[10]
    c1 = (11*pow(9,-1,m)*p-3*pow(4,-1,m)*hmr)%m
    c2 = (85*pow(27,-1,m)*p-15*pow(8,-1,m)*hmr)%m
    assert gcd(c1,c2,m)==1
    base = total(reduce(small,listing(0,0)+tail,initial))%m
    a,b = next((i,j) for i in range(m) for j in range(m)
               if (base+i*c1+j*c2-z)%m==0)
    word = head+listing(a,b)+tail
    assert len(word)==n and word[-1]==0 and not area(word)
    if full:
        h,g = [total(reduce(ext,word,y)) for y in P]
        assert g==h+2 and h%m==z%m
        assert abs(h-target)<=11562*2**r*3**(n-r)
    else:
        for j,y in enumerate(P):
            assert (total(reduce(small,word,y))-z-2*j)%m==0
    return n


if __name__ == '__main__':
    for y in P:
        assert sum(y)==8310
        assert sum(y[i] for i in range(24) if i%12 in (3,5,9,11))==C
    for m in (5,7,11,23,35,61):
        n = program((2,3,2,0,1),29,m,(19,13),3,full=True)
        print('Full integer pair checked. Modulus, width',m,n)
    for m in (5,7,11):
        for z in range(m):
            for addr in ((1,1),(17,8),(3,1)):
                program((3,0,1),7,m,addr,z,full=True)
        print('All residues at three scales checked modulo',m)
