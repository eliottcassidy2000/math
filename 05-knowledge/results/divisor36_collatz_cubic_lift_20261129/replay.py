from collections import defaultdict
from itertools import permutations
from math import gcd
from fractions import Fraction

free = [(4,0),(3,0),(2,0),(4,1),(3,1),(4,2)]
labels = list(permutations(range(5)))

def board(mask):
    a = [[int(i>j) for j in range(5)] for i in range(5)]
    for k,(i,j) in enumerate(free):
        if mask>>k&1:
            a[i][j],a[j][i]=0,1
    own = min(tuple(a[i][j] if not rev else a[j][i]
                    for k,i in enumerate(order) for j in order[k+1:])
              for order in labels for rev in (0,1))
    h = sum(all(a[i][j] for i,j in zip(order,order[1:])) for order in labels)
    x,b,u,c,y,v = [(mask>>k)&1 for k in range(6)]
    return (u+v,b,c), own, h

def swap(d):
    a,b,c=d
    return a,c,b

def val2(n):
    return (n & -n).bit_length()-1

def affine(word,m):
    l,b=1,0
    for a in word:
        half=pow(2,-a,m)
        l,b=(3*l*half)%m,((3*b-1)*half)%m
    return l,b

def mult_order(l,m):
    x=l
    d=1
    while x!=1:
        x=x*l%m
        d+=1
    return d

def main():
    cls,hgt=defaultdict(set),defaultdict(set)
    for mask in range(64):
        d,o,h=board(mask)
        if d in [(0,0,0),(2,1,1)]:
            continue
        cls[d].add(o)
        hgt[d].add(h)
    assert set(cls)==set(hgt) and len(cls)==10
    assert all(cls[d]==cls[swap(d)] and hgt[d]==hgt[swap(d)] for d in cls)
    assert {d for d in cls if len(cls[d])>len(hgt[d])}=={(1,0,1),(1,1,0)}
    for obj,expected in [(cls,(36,14,25)),(hgt,(34,14,24))]:
        n=sum(map(len,obj.values()))
        f=sum(len(z) for d,z in obj.items() if d==swap(d))
        quot=len({(min(d,swap(d)),v) for d,z in obj.items() for v in z})
        assert (n,f,quot)==expected
    seeds=[(1,), (5,7), (17,25,37,55,41,61,91)]
    words=[tuple(val2(3*x-1) for x in cyc) for cyc in seeds]
    for cyc,w in zip(seeds,words):
        assert tuple((3*x-1)//(2**a) for x,a in zip(cyc,w))==cyc[1:]+cyc[:1]
    for p,orders,phases in [(7,[6,3,2],[4,4,1]),(37,[36,36,4],[26,26,1]),
                            (61,[12,20,60],[13,1,47])]:
        ls=[affine(w,p)[0] for w in words]
        assert [mult_order(l,p) for l in ls]==orders
        assert [pow(l,(p-1)//3,p) for l in ls]==phases
    # First prime whose cubic phases distinguish all three.
    primes=[p for p in range(7,62,6) if all(p%j for j in range(2,int(p**0.5)+1))]
    separates=lambda p: len({pow(affine(w,p)[0],(p-1)//3,p) for w in words})==3
    assert [p for p in primes if separates(p)]==[61]
    m=9*7*37
    w=words[1]
    assert [t for t in range(1,37) if affine((1,)*t+w,m)==affine(w,m)]==[36]
    for j in range(1,6):
        t=36*j
        variant=(1,)*t+w
        assert affine(variant,m)==affine(w,m)
        x=1+Fraction(1,2)/(Fraction(9,8)*Fraction(3,2)**t-1)
        assert 1<x<2
        assert gcd(x.denominator,m)==1 and (x.numerator-5*x.denominator)%m==0
    print('36→34, reflection 25→24; cubic phases and affine clones verified')

if __name__=='__main__':
    main()
