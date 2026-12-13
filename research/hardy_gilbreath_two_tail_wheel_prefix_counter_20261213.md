# Exact quadratic-size counter for the two-tail prime wheel

[Ramanujan's finite correction](https://github.com/eliottcassidy2000/math/commit/5314eb97cb8d21d9293f5ca14f8d3d8b296ef33a) uses offset labels a=2u−1 and b=4u−1+2v, with 0≤u≤k−3 and 0≤v<k+u(u+1). One can count all v at once for each u: mark positive odd multiples of every prime p≤k where 2 is primitive, and prefix-sum the unmarked odd integers. If |a| passes, the v choices are exactly the odd integers in
```
[4u−1, 4u−1+2(k+u(u+1)−1)].
```
Negative endpoint −1 is allowed once, at u=0. The largest b is exactly 2k²−4k−3, so raw last offsets 2b really do approach 4k², rather than 3k².

**Exact cap-edge veto.** If p=k+1 is an odd prime where doubling is primitive, the unchanged prefix contributes k−1 distinct shifted residues, namely the negatives of powers with exponents 3 through k+1. Only 0 and −4 are missing. The two marked shifted positions are 4a and 2b: veto exactly when their residues are {0,−4}. Keep two extra prefix ledgers of allowed b in residues 0 and −2 to subtract these cases. If doubling is not primitive at p=k+1 the shorter subgroup orbit plus two tail sites cannot fill p classes (for the small exceptional k=3 window direct checking gives no extra odd prime). Larger p cannot veto because there are only k+1 sites. This counts the wheel only, not prime occurrences.

The work is O(k² log log k) elementary operations and O(k²) memory with an ordinary multiples sieve, instead of enumerating the cubic number of shapes. Checked against literal residue sets at k=4,8,10,12,18,28,36, including the exceptional-prime adjustment. At k=10 the extra p=11 veto changes 90 to 85. At k=256 the count is 686,975; at k=1024 it is 38,575,217; at k=2048 it is 272,456,713.

```python
from math import isqrt

def artin(p):
    if p < 3 or any(p%d == 0 for d in range(2,isqrt(p)+1)): return False
    x, order = 2, 1
    while x != 1:
        x, order = 2*x % p, order+1
    return order == p-1

def count(k):
    M = 2*k*k-4*k-3
    bad = bytearray(M+1)
    for p in range(3,k+1,2):
        if artin(p):
            for n in range(p,M+1,2*p): bad[n]=1
    p=k+1
    edge=artin(p)
    from array import array
    F=array('I',[0])*(M+1)
    G=array('I',[0])*(M+1) if edge else None
    H=array('I',[0])*(M+1) if edge else None
    for n in range(1,M+1):
        ok=(n%2==1 and not bad[n])
        F[n]=F[n-1]+ok
        if edge:
            G[n]=G[n-1]+(ok and n%p==0)
            H[n]=H[n-1]+(ok and (n+2)%p==0)
    ans=0
    def between(A,L,U): return A[U]-A[max(0,L-1)]
    for u in range(k-2):
        a=2*u-1
        if bad[abs(a)]: continue
        L=4*u-1
        U=L+2*(k+u*(u+1)-1)
        ans += between(F,L,U)+(u==0)
        if edge and 4*a%p==0: ans-=between(H,L,U)
        if edge and 4*a%p==(-4)%p: ans-=between(G,L,U)
    return ans

for k,n in [(4,6),(10,85),(36,2578),(256,686975),(1024,38575217),(2048,272456713)]:
    assert count(k)==n
```
