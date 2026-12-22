# Three adaptive residue reads recover the apex on two actual prime cubes

On the [16 certified consecutive-prime windows](https://github.com/eliottcassidy2000/math/blob/2117e46993aaa0318d2c15e7977aeae97cca2ee2/research/hadamard-gilbreath-two-full-consecutive-prime-cubes-mod30030.md), assume the unknown start is one of the displayed starts. A probe asks whether that start is r modulo p. Using only p≤17 cannot determine the apex at all. At p≤19 the exact worst-case count is four adaptive or six fixed questions. At p≤23 it drops to three adaptive or four fixed. This reads a promised finite fixture, not an arbitrary prime block.

An optimal adaptive rule at cap 23 starts with n≡1 mod 17, which gives apex zero if true. Otherwise ask n≡14 mod 17. On yes, apex six iff n≡6 mod 23. On no, apex six iff n is **not** 1 mod 23. A fixed bank adds both final questions.

```python
from itertools import combinations
from functools import cache
N=[384948455189,64339406429,55618694429,264471398489,
   6876370799,103058106449,1421961839,189607389269,
   192201503869,112292574769,22644496249,642547329799,
   97648415239,415764553579,34474094029,70160725009]
A=sum(1<<i for i in range(16) if (i%8).bit_count()%2)
U=(1<<16)-1
for cap,expected in [(17,(99,99)),(19,(4,6)),(23,(3,4))]:
    C={sum(1<<i for i,n in enumerate(N) if n%p==r)
       for p in (2,3,5,7,11,13,17,19,23) if p<=cap for r in range(p)}-{0,U}
    @cache
    def opt(S):
        if not(S&A and S&(U^A)):return 0
        return min([99]+[1+max(opt(S&c),opt(S&~c)) for c in C if 0<S&c<S])
    D={tuple(c for c in C if ((c>>i)^(c>>j))&1)
       for i in range(16) for j in range(i+1,16) if ((A>>i)^(A>>j))&1}
    fixed=99 if () in D else next(k for k in range(len(C)+1)
              if any(all(set(R).intersection(d) for d in D) for R in combinations(C,k)))
    assert (opt(U),fixed)==expected
    if cap==23:
        for i,n in enumerate(N):
            b=0 if n%17==1 else (n%23==6 if n%17==14 else n%23!=1)
            assert b==((A>>i)&1)
```

The switch marginals and shared starting phase in the two cubes therefore hide the answer, but extending the arithmetic readout only slightly separates it. The statement concerns the displayed starts; no guarantee holds for arbitrary members of the same progressions.
