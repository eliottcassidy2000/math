from fractions import Fraction as Q

for p in (5,7,11,13,17,19,23,29,31):
    split = any(x*x % p==3 for x in range(p))
    smooth = 1+sum((y*y-d*d*(2*d+3))%p==0
                   for y in range(p) for d in range(p) if (d,y)!=(0,0))
    assert smooth == (p-1 if split else p+1)
    if split:
        continue
    for j in (1,2,3):
        M=p**j
        pairs=[(d,y) for d in range(0,M,p) for y in range(0,M,p)
               if (y*y-d*d*(2*d+3))%M==0]
        assert len(pairs)==p**(2*(j//2))
        assert all(d%p**((j+1)//2)==y%p**((j+1)//2)==0 for d,y in pairs)
        if p>7:
            break

X,Y=Q(65),Q(500)
rhs=lambda x:x**3-75*x-19750
assert Y*Y==rhs(X)
s=(3*X**2-75)/(2*Y)
x=s*s-2*X
assert s==Q(63,5) and x==Q(719,25)
assert (s*(X-x)-Y)**2==rhs(x)
def F(x): return (x**3-x)//6
for c in range(14,1000):
    a=(c-1,c-5,c-5,c+13,5)
    b=(c+2,c+6,c+6,c-12,15)
    assert sum(map(F,b))-sum(map(F,a))==1
print("Nonsplit and split fibers, exact elliptic doubling, and 986 unit moves checked.")
