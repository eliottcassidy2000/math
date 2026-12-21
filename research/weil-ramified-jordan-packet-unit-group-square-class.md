# At p=3 the ramified Jordan centralizer remembers the square class

The [ramified packet types](gauss-jordan-ramified-packets-two-square-classes.md) have distinct algebras A_u=(Z/p^r)[T]/(T^(p+1)−pu) but identical abstract [algebra automorphism groups](euler-jordan-packet-automorphism-sign-split.md). Their **matrix centralizers**, which are the abstract multiplicative groups A_u^×, behave differently at p=3. The difference persists at every depth r≥2, without a named uniformizer in the unit-group readout.

Write d=p+1, and P=1+(T), the p-primary unit group; the prime-to-p part is C_(p−1). At p=3 choose the square-class representatives u=1,−1. The invariant factors of P are
```
p=3, u= 1: C_(3^(r+1)) × C_(3^r) × (C_(3^(r−1)))²;
p=3, u=−1: C_(3^(r+1)) × (C_(3^(r−1)))³ × C₃;
p≥5: C_(p^(r+1)) × (C_(p^r))^(d−3) × (C_(p^(r−1)))², for both square classes.
```
In particular at p=3 the two groups have exactly 81 and 243 elements killed by cubing, respectively, independently of r≥2. The difference is the extra cube-root family, not the largest order, which is the same.

## Filtration calculation

Let v be the T-adic order, truncated at dr for zero; v(p)=d. Every layer has residue size p. For z=1+x with v(x)=1 the first p-th power has v(z^p−1)=p, from the unique lowest term x^p, and every further p-th power increases the valuation by d until zero. Thus after s≥1 powers the valuation is min(dr,ds−1). For p≥5 and v(x)≥2, the unique lowest term is px, since d+v(x)<p v(x), and each power raises the valuation by d. For p=3 and v(x)≥3 the same argument holds. At p=3,v(x)=2,u=1, the two tied terms px and x³ have combined leading coefficient a+a³=2a≠0 in F₃ (a is the leading digit of x). Thus that case too increases by d at each step.

The exceptional case is p=3,u=−1,v(x)=2. Then T⁴=−3, so ζ=(−1+T²)/2 satisfies ζ²+ζ+1=0. The three roots 1,ζ,ζ² have pairwise difference of valuation two, and their residues after writing 1+aT² give all three digits a. Thus any z with v(z−1)≥2 lies within valuation at least three of exactly one cube root η. Factorization of z³−1 shows its valuation is min(4r,4+v(z−η)): the other two root factors have valuation exactly two. Later cubings raise the valuation by four until zero. This also covers η=1.

For either p≥5 or the ternary square class, the base-p logarithms of the size of the subgroup killed by p^s are ds for 1≤s<r, then dr−2 for s=r, and dr−1 for s=r+1. At s=r the only excluded units in P are those of valuation one. For the ternary nonsquare class, the low-s logs are instead 4s+1 for 1≤s<r, because there are three disjoint root neighborhoods, each of thickness T^(4(r−s)); the last two logs are unchanged. Successive differences count cyclic factors of order at least p^s, which gives the displayed factors.

Exact replay of every principal unit for both ternary classes at r=2 and r=3 agreed. The respective cube-power kernel counts at depth two were (81,729,2187) and (243,729,2187); at depth three they were (81,6561,59049,177147) and (243,19683,59049,177147).

This supplies a group-only distinguishing read **after selecting the packet centralizer**. It does not give a characteristic choice of one centralizer inside an unmarked later rung, nor a group update deciding a machine branch. At p≥5 even this full abstract centralizer read loses the square-class bit.
