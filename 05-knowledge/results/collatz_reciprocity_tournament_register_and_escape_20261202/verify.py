from math import isqrt
def T(x): return (3*x-1)//2 if x&1 else x//2
def bits(x,k):
    a=[]
    for _ in range(k): a.append(x&1); x=T(x)
    return a
def legendre(a,p): return pow(a%p,(p-1)//2,p)
p=[179,631,1423,4091]
arcs={(0,1),(0,2),(1,2),(1,3),(2,3),(3,0)}
assert all(a%4==3 and all(a%d for d in range(2,isqrt(a)+1)) for a in p)
assert {(i,j) for i in range(4) for j in range(4) if i!=j and legendre(p[i],p[j])==1}==arcs
assert [''.join(map(str,bits((a-1)//2,6))) for a in p]==['111011','100010','101101','110001']
for x in range(4096):
    N=2*x+1
    assert (-1)**x==(-1)**((N-1)//2)
    assert (-1)**T(x)==(-1)**((N*N-1)//8)
for k in range(1,10):
    assert len({tuple(bits(x,k)) for x in range(2**k)})==2**k
    for x in range(2**k):
        a,b=bits(x,k),bits(x+2**(k-1),k)
        assert a[:-1]==b[:-1] and a[-1]!=b[-1]
r=u=o=0
prefix=[]
for j,w in enumerate([1,1,1,0]*5):
    delta=(w-u)&1
    r+=2**j*delta
    u=(3**w*(u+3**o*delta)-w)//2
    o+=w
    prefix.append(w)
    assert bits(r,j+1)==prefix
    if j%4==3:
        assert 11*r%2**(j+1)==19%2**(j+1)
        assert r==[9,25,3353,23833,285977][j//4]
