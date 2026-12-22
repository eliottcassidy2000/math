# Exact fault costs on the two consecutive-prime cubes

For the [16 certified starts](https://github.com/eliottcassidy2000/math/blob/2117e46993aaa0318d2c15e7977aeae97cca2ee2/research/hadamard-gilbreath-two-full-consecutive-prime-cubes-mod30030.md), ask single named residue questions at primes up to the cap. No repeating identical answer columns. Exact costs (one erasure adaptive, one erasure fixed, one wrong fixed): cap 19 gives (6,14,impossible), and cap 23 gives (5,10,16). This uses the promised list only.

```python
from functools import cache
N=[384948455189,64339406429,55618694429,264471398489,6876370799,103058106449,1421961839,189607389269,192201503869,112292574769,22644496249,642547329799,97648415239,415764553579,34474094029,70160725009]
U=(1<<16)-1
A=sum(1<<i for i in range(16) if (i%8).bit_count()%2)
for cap,target in [(19,(6,14,99)),(23,(5,10,16))]:
    C=sorted({sum(1<<i for i,n in enumerate(N) if n%p==r)
              for p in (2,3,5,7,11,13,17,19,23) if p<=cap
              for r in range(p)}-{0,U})
    @cache
    def adaptive(S,d,b):
        if not(S&A and S&(U^A)):return True
        if not d:return False
        for j,c in enumerate(C):
            T=S&c
            if j==b or T in (0,S):continue
            if b<0 and not adaptive(S,d-1,j):continue
            if adaptive(T,d-1,b) and adaptive(S^T,d-1,b):return True
        return False
    P={sum(1<<k for k,c in enumerate(C) if ((c>>i)^(c>>j))&1)
       for i in range(16) for j in range(i+1,16) if ((A>>i)^(A>>j))&1}
    P=[x for x in P if not any(x!=y and x&y==y for y in P)]
    def fixed(d):
        if any(x.bit_count()<d for x in P):return 99
        best=len(C); seen=set()
        def search(S):
            if S in seen or S.bit_count()>=answer[0]:return
            seen.add(S)
            R=[x&~S for x in P if (x&S).bit_count()<d]
            if not R:
                answer[0]=S.bit_count()
                return
            x=min(R,key=int.bit_count)
            while x:
                y=x&-x
                x^=y
                search(S|y)
        answer=[best]
        search(0)
        return answer[0]
    assert (next(d for d in range(10) if adaptive(U,d,-1)),fixed(2),fixed(3))==target
```

A fixed bank needs distance two for one announced erasure and distance three for one silent error, for every opposite-apex pair. Every completion must add a column from any currently unmet disagreement, which proves the exhaustive fixed branching. In the adaptive tree answered columns are constant on the surviving support, so only the erased column needs an explicit exclusion mark. The recurrence certifies both existence and optimality.
