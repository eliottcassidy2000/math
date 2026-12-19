# The {1},{5},{8} remainder triple is locally directional

Answer the local part of the [threshold-12 interior-load question](https://github.com/eliottcassidy2000/math/commit/41084f8073d4aa261595c52dbd39f0ca3cda777d). Take unit discarded cofactors, and put the three singleton menus in any order on n,n+1,n+2.

**Exactly four of the six orders survive all local tests.** The {8} site may be centered or on the right, but not on the left. Every odd prime admits all six orders. This stands in contrast to the [threshold-15 local model](https://github.com/eliottcassidy2000/math/commit/047423ebe62714a18417e6c95d3c98a1a807d222). We also give exact local densities and the criterion at a specified odd prime for requiring a retained nonzero valuation at a named site.

## What is tested

For menu {s}, the global shape with no discard is b_s^(12+s)u_s^12 for squarefree b_s, so at a prime p the possible valuations are zero, 12a for a≥1, or 12+s+12a for a≥0. The unit part is in the gcd(12,s)-th powers of Z_p^×, exactly: the image of the product of 12th and (12+s)-th powers is the gcd-th powers by Bézout in the unit group. Restricting the valuation of b_s to 0 or 1 imposes no additional restriction on its unit. Thus the {1} and {5} sites have free units, and the {8} site requires a fourth-power unit. Write
```
D_s(p)=(1−1/p)(p^(−12)+p^(−(12+s)))/(1−p^(−12)).
```
This is the Haar measure of the allowed *positive* valuations before imposing any unit test.

## The oriented condition at 2

The two even positions cannot be the endpoints: one would have valuation exactly one, disallowed. Therefore n+1 is even and has valuation at least 12. The odd endpoints consequently reduce to −1 and +1 mod 16, in that order. An odd fourth power is exactly a unit congruent to 1 mod 16. If the {8} site is at the left endpoint, the order is impossible. If it is on the right, its unit condition is automatic and the 2-adic measure is D_s(2), where s∈{1,5} is the central menu. If it is centered, the allowed even valuation is that of menu {8}, and its odd unit is a fourth power with conditional probability 1/8. The measure is D_8(2)/8. Both survive.

## Every odd prime

Let j be the {8} site and let H_p be the subgroup of fourth powers in F_p^×, of index g=gcd(4,p−1). For odd p an eligible residue of the unit part lifts to a fourth power in Z_p^× by the simple-root criterion. For an anchor residue a∈H_p of n+j, either both other sites are units, or exactly one site i is zero mod p (if a=j−i). In the first case the whole class contributes 1/p. In the second, choose any allowable positive valuation at i by setting n+i=p^e; this leaves the anchor unit in the same residue class, and the other site is a unit. The contribution is D_(s_i)(p). Finally, in the zero residue class of the anchor the other two sites are units and the contribution is D_8(p)/g. Therefore the exact density is
```
 (|H_p| − number of i≠j with j−i∈H_p)/p
 + Σ_(i≠j, j−i∈H_p) D_(s_i)(p)
 + D_8(p)/g.
```
It is positive for all odd p. If forcing valuation exactly 12+s_i at a nonanchor i, the condition is precisely j−i∈H_p; at the anchor, forcing valuation 20 is always possible. At 73, 89 and 113 all ±1,±2 are fourth powers, so these three primes can mark the three named nonzero channels independently on any of the four surviving orders. For instance Euler’s finite-field test uses (-1)^((p−1)/4)=2^((p−1)/4)=1 at all three primes. Add the 2-adic witness and apply CRT. This supplies genuine integers realizing any such finite bank of local conditions, but not global support at untested primes.

No claim of a global consecutive triple is made. The oriented 2-adic cut removes two orders before a search for integer realizations of the LP.
