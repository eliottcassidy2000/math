# Dependent phase clocks in the 215-root Pollock orbit

**PROVED** (the density is along one orbit, not among all cube roots).
This extends [Hadamard's pinned FCC family](hadamard-pollock-nonpaired-pell-fcc-outside-affine-atlas.md) and [Riemann's six-prime sieve](riemann-pollock-pell-frozen-seven-and-independent-clocks.md), using [the separate 75-root orbit's exact phase-masking method](pollock-pell-outside-affine-atlas-exact-phase-density.md). The key extra datum is which *named phase* in one clock meets a named phase in another. Hit counts alone are insufficient.

Let `(k,L)=M^n(43,157)`, with `M=[[241,66],[880,241]]`, and `m=5k`. The exact signed positive FCC representations of m³ from Hadamard exist throughout. In their pinned chart, a paired representation requires `(25k²+5)/6` to be a sum of two squares. Write `f(k)=25k²+5`. An odd valuation of f at a prime 3 mod 4 other than 3 obstructs every paired pinned representation. The norm identity also gives `f(k)=(15/8)(L²+7)`; thus v7(f)=1 whenever L is divisible by 7, by direct valuation, not just by finite replay of the frozen clock.

**Result.** The union of the odd-valuation obstructions at `7,23,67,107,127,163,347,443` has exact density
`80820626092482487 / 115635624512192512 = 69.8924976…%`.
The nonempty 263-mask adds zero. This is a certified lower bound on the lower density of orbit points with no pinned paired solution; a surviving point need not admit pairing.

## Named phase tests and exact union

For the additional primes, t is the state period mod p; the hit phases are the n mod t on which f vanishes. The last two columns specify `M^t=I+p[[0,b],[c,0]] mod p²` and derivatives `50kbL mod p` in hit-phase order.

| p | t | hit phases | b,c | derivatives |
|---|---:|---|---|---|
| 127 | 63 | 18,27 | 59,67 | 124,3 |
| 443 | 221 | 68,176 | 292,54 | 53,390 |
| 263 | 66 | 13,46 | 128,41 | nonessential |

In any hit phase with derivative a unit, binomial expansion of `(M^t)^(p^a)` gives a unit increment of the next valuation digit. Inductively, conditional on that phase, the exact probability of odd valuation is `w(p)=p/(p+1)`. For joint probabilities, truncate at a common finite valuation: CRT applies to the lift digits after imposing all compatible base phases. In the bank of eight primes, none of the primes with nonconstant lifts divides a base period. The omitted tails have total upper density tending to zero.

* The `{7,23,127}` group: phase 1 mod 3 is already killed by 7. Phase 2 always survives this group. In phase 0, the 23-survival probability is 1/24, and both 127 hits lie there, in two of its 21 subphases. The two digit filters are conditionally independent. Hence the survivor fraction for this group is
  `A=1/3 + (1/72)(1−(2/21)w(127))=33473/96768`.
  By contrast both 263 hits are 1 mod 3: every hit is discarded by 7 before the 263 valuation is read.
* The `{67,443}` group: the base periods 17 and 221 share the full 17. Of the two 443 hit phases, only 68 is 0 mod 17; phase 176 is 6. The joint hit therefore has base density 1/221, not 2/(17·221). The digit filters are independent on that phase. The survivor fraction is
  `B=1−w(67)/17−2w(443)/221+w(67)w(443)/221=2085047/2224144`.
* The base periods of these two groups and the three remaining clocks are mutually coprime (use 63,221,53,41,173). The exact overall exclusion is
  `1−A B (1−2 w(107)/53)(1−w(163)/41)(1−2 w(347)/173)`.

## Reproduce the new finite data and final fraction

```python
from fractions import Fraction as F
def audit(p,t):
    k,l=43%p,157%p
    a,b,c,d=1,0,0,1
    rows=[]; q=p*p
    for i in range(t):
        if (25*k*k+5)%p==0: rows.append((i,k,l))
        k,l=(241*k+66*l)%p,(880*k+241*l)%p
        assert ((k,l)==(43%p,157%p)) == (i+1==t)
        a,b,c,d=(241*a+66*c)%q,(241*b+66*d)%q,(880*a+241*c)%q,(880*b+241*d)%q
    assert a==d==1 and b%p==c%p==0
    return [i for i,k,l in rows],(b//p,c//p),[50*k*(b//p)*l%p for i,k,l in rows]
assert audit(127,63)==([18,27],(59,67),[124,3])
assert audit(443,221)==([68,176],(292,54),[53,390])
assert audit(263,66)[:2]==([13,46],(128,41))
def w(p): return F(p,p+1)
A=F(1,3)+F(1,72)*(1-F(2,21)*w(127))
B=1-w(67)/17-2*w(443)/221+w(67)*w(443)/221
survive=A*B*(1-2*w(107)/53)*(1-w(163)/41)*(1-2*w(347)/173)
assert 1-survive == F(80820626092482487,115635624512192512)
```

This does not extend the construction to a new root class. It quantifies the advantage of keeping the signed cubic coordinate and shows why a new local obstruction may add partial information or none at all.
