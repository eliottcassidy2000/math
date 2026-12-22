# Binary-decimal square quotients: a two-sided sieve through root 10^12

**Finite-exact theorem.** There are no positive integers A,B with decimal digits only 0/1 and B=n²A, for any 2≤n≤10^12 other than a power of ten. No restriction on the lengths of A,B. This is a larger finite claim than excluding binary-decimal squares themselves (A=1), but not an all-root proof. The general binary-decimal square conjecture is discussed in [Crux Mathematicorum OC691](https://cms.math.ca/wp-content/uploads/2025/02/Wholeissue_51_2.pdf#page=23).

This combines [Neményi's finite-return theorem](https://github.com/eliottcassidy2000/math/commit/012f8c1dfe0493efb7ac9a0a1359d75ae5c4ea6e) and the peer universal mantissa sieve ([Gauss](https://github.com/eliottcassidy2000/math/commit/47664699f68762996941e5eea55dc0da993aaa98)), with a reverse rather than forward carry check.

## Exact zero-register reduction for a finite bank

If a real x has unbounded runs of 6 with infinitely many 7s, and x and m_j x eventually have 6/7 tails for every j in a finite bank, then all m_j≡1 mod3: shift into longer and longer zero runs after subtracting 2/3. The shifted inputs tend to 2/3, and multiplication must send this point into the closed 6/7 Cantor set. Write y_i,z_ji for the corresponding binary decimal fractional tails after a common shift by i digits. Then c_ji=m_j y_i−z_ji is an integer in [0,floor(m_j/9)]. At the start of a sufficiently long zero run all c_ji=0, since m_j y_i<1 and z_ji≤1/9. Choose two such common zero registers with a 1 between them. The equations telescope to one finite positive binary decimal A whose products B_j=m_j A are all finite binary decimals. Conversely one such packet yields an irrational x by placing copies of A at increasing gaps (wide enough that all products B_j do not overlap) and adding 2/3. This includes simultaneously all prescribed powers in a finite bank. The finite-bank criterion is exact at the existence level, not a claim that any specific x has these runs.

For a single m, the carry graph has edges c→10c−m u+v with u,v∈{0,1}. Its nontrivial zero returns are exactly positive finite binary packets.

## Two-sided exact square sieve

Strip powers of ten from n. Then n² is not divisible by ten; if B=n²A, A and B have the same number of trailing zeros and after removal both end in 1. Their last two digits are 01 or 11. Modulo 100 their quotient is one of 1,11,91. Since the square of a unit ending in 1 or 9 has an even tens digit, n²≡1 mod100. Hence n≡±1 mod50.

Write A=10^a y and B=10^b z, where y,z belong to K={1+Σ b_i10^-i:b_i∈{0,1}}. Then with L=b−a, 0≤L≤24 for n≤10^12, we have n²=10^L z/y. A pair of finite binary mantissa prefixes p,q, each of length t+1 beginning in 1, encloses y and z in [p,p+1/9]/10^t and [q,q+1/9]/10^t. Thus
    ceil(10^L·9q/(9p+1)) ≤ n² ≤ floor(10^L·(9q+1)/(9p)).
Recursively refine both prefixes, preserving both endpoints, until the possible root interval contains at most 101 integers. Enumerate only ±1 modulo 50, deduplicating across intervals.

Instead of forward multiplication from register zero (which may have millions of reachable states), go backward from the final nontrivial return. Its only possible incoming nonzero predecessor is c=(n²−1)/10, with bits u=v=1. Its predecessors are (c+n²u−v)/10 when integral and inside the carry bounds. Excluding zero from its backward reachable set excludes *every* nontrivial finite packet regardless of length.

The exact mantissa cover passed 487,143 distinct candidate normalized roots. All reverse searches exhausted without meeting zero; maximum reverse reachable set size 4,095; no resource cutoff was hit. This verifies the stated range, including roots divisible by three, so it is not merely the 6/7 baseline case. The earlier forward-only check through 10^6 is independently consistent.

Reproducible direct version (integers throughout):
```python
from math import isqrt
BOUND=10**12

def reverse(m):
    hi=m//9
    if (m-1)%10 or (m-1)//10>hi:
        return False,0
    start=(m-1)//10
    todo=[start]; seen={start}
    for s in todo:
        for u in (0,1):
            for v in (0,1):
                a=s+m*u-v
                if a%10: continue
                c=a//10
                if not 0<=c<=hi: continue
                if c==0: return True,len(seen)
                if c not in seen:
                    seen.add(c); todo.append(c)
    return False,len(seen)

done=set(); maxstates=0
for L in range(25):
    scale=10**L
    stack=[(1,1)]
    while stack:
        p,q=stack.pop()
        a=(scale*9*q+9*p)//(9*p+1)
        b=scale*(9*q+1)//(9*p)
        if a>b: continue
        lo=isqrt(a); lo+=lo*lo<a
        hi=min(BOUND,isqrt(b)); lo=max(2,lo)
        if lo>hi: continue
        if hi-lo<=100:
            for s in (1,49):
                for n in range(lo+(s-lo)%50,hi+1,50):
                    if n in done: continue
                    done.add(n)
                    found,states=reverse(n*n)
                    assert not found
                    maxstates=max(maxstates,states)
        else:
            stack.extend((10*p+u,10*q+v) for u in (0,1) for v in (0,1))
assert len(done)==487143
assert maxstates==4095
```

## Consequences and connections

For every n≤10^12 not a power of ten, on the actual prime-half-gap parity carrier x=0.(6+u_i), the number n²x has infinitely many outsiders. [Shiu](https://doi.org/10.1112/S0024610799007863) supplies arbitrarily long zero runs of the binary prime-half-gap tape and both classes mod4 ensure infinitely many ones. This applies to arbitrary integer multipliers squared, not only repunits or sparse 0/1 roots. The same conclusion holds for **any** nonconstant 6/7 tail with arbitrarily long 6-runs, regardless of where those runs occur.

- [Syracuse reverse ternary guard](https://github.com/eliottcassidy2000/math/commit/239db2b9fdb05cb14151c19af2dcd57c53f488f1): examine the high-selectivity return target first, instead of exploding the forward tree.
- [Dyadic wedge degenerate reverse Smith digits](https://github.com/eliottcassidy2000/math/commit/758d6539f03f9ccb3e731274795edf0f16d72c4a): retain exact low digits even at failed pivots; here the units and tens jointly impose the four square-root residue classes.
- [August Pell-prefix loneliness](https://github.com/eliottcassidy2000/math/commit/bdbffd8cc6bc139cfe0bb06be6623e5887e13463): keep the exact rational phases rather than decimal approximations; our mantissa intervals are evaluated as exact rational square bounds with no floating comparisons in the certificate.

The all-root quotient problem is open here, stronger than the original Crux binary-square problem. The π-specific long-zero and digit-occurrence conjectures are still unproved.
