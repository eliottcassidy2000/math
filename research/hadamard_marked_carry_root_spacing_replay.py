"""Exact enclosures for locally admissible spacing and one prime witness."""
from math import isqrt
P=1<<160
A=(isqrt(5*P*P)-P)//2
rows=[[2,2,[2,2,8,8,34,34,144,144]],[3,6,[18,18,42,144,144,144,144,1974]],[4,6,[18,42,102,144,144,144,1830,1974]],[5,30,[60,330,720,720,1830,1830,13530,13530]],[6,30,[60,330,720,1830,1830,1830,13530,13530]]]
checks=0
for L,M,steps in rows:
    for K,target in enumerate(steps,1):
        for s in range(M,target+1,M):
            d=abs(A*s-((A*s+P//2)//P)*P)
            c=(L-1)*(1<<K)
            good=(d+s)*c<P
            bad=(d-s)*c>P
            assert good!=bad
            assert good==(s==target)
            checks+=1
assert checks==3566
def B(n):
    return (isqrt(5*(n+1)**2)-n-1)//2
def word(n):
    return tuple(B(m*n)-m*B(n) for m in (2,4,8,16))
def prime(n):
    return n>=2 and all(n%i for i in range(2,isqrt(n)+1))
assert {word(n) for n in (19,163,307)}=={(0,-1,-2,-4)}
assert all(map(prime,(19,163,307)))
assert not any(all(map(prime,(n,n+144,n+288))) and len({word(n+j*144) for j in range(3)})==1 for n in range(5,19,2))
print(checks, (19,163,307))
