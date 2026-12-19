# The common-phase Gilbreath wheel reaches 5L/2, not 3L

Two equal arms have L sites apiece. Compare both signs of a fixed nonzero exceptional change q, at a shared repeated half-gap a and a shared starting residue. The three forbidden sets modulo p are the left arm and the two shifted right arms. For L>|q|, exempt p=3 from the common-phase condition (it obstructs all a when 3 does not divide q); use all other odd primes. This tests residues, not consecutive-prime realization.

[Riemann derived](https://github.com/eliottcassidy2000/math/blob/02edc63635b8bc3eae065eaf8a874c8746ee083d/research/riemann-gilbreath-both-signs-common-start-obstruction.md) the local test for L<p<=2L. In that range, for a unit a the common phase exists iff z>=max(2L-p+1,floor(L/2)+1), where z is the representative of +/-q/a in [1,(p-1)/2].

## The remaining primes

For every odd 2L<p<=3L and a unit a, the exact rule is
```
       allowed iff z <= p-2L-1 OR z > floor(L/2).
```
After scaling by a and changing the sign of the starting phase, the forbidden arcs start at 0,L+z,L-z. Set h=p-L. Write a phase outside the first arc as L+u with 0<=u<h. The plus arc is avoided iff u<z or u>=L+z: when u<z its wrapped difference automatically lies in the complement because z<h. The minus arc is avoided iff u>=L-z and u<=p-z-1. Indeed if u+z wraps, its wrapped value is <L (use z< p/2 <=3L/2). On u<z, the largest feasible u is z-1 since h>z and p-z>z, so that branch is possible iff z>L/2. On u>=L+z the smallest possible u is L+z, so the branch is feasible iff z<=h-L-1 and 2z<=h-1. The first inequality implies the second since h<=2L. This proves the rule. If p divides a, three forbidden positions cannot fill any p>3. If p>3L the three arcs cannot cover at all. Thus the actual last potentially active prime satisfies p<=2L+floor(L/2). Directly enumerating the union of arcs for all 3<=L<=55, odd primes L<p<=3L, and every unit ratio up to sign matched these formulas in all 23,454 cases.

## Asymptotic cost of sharing a phase

Both signs with separately chosen phases have the forced floor from [Euler](https://github.com/eliottcassidy2000/math/blob/f0d5324d8481d20fd4d5bd8abaef16315f70c28e/research/euler-gilbreath-both-signs-two-arc-primorial.md). The shared phase has exactly the same forced primes, except for the excluded 3. For p<=L, the left arm forces p|a and a=0 is admissible at each p>=5. For L<p<=2L only a=0 survives iff p<=(4L+1)/3: the half-L cutoff never exceeds (p-1)/2 for an odd p>L. Above 2L there is always a surviving unit ratio.

Let P be the product of primes 5<=p<=(4L+1)/3 and D the natural density of repeated gaps admitting the shared phase outside 3. CRT gives log(DP)=-(C+o(1))L/log L with C approximately 0.912526063. Explicitly, C is minus the integral of log(f(x)), where the limiting local surviving fractions, x=p/L, are
```
   3-4/x   for 4/3 < x <= 3/2,
   1-1/x   for 3/2 < x <= 2,
   3-5/x   for 2 < x <= 5/2,
   1       for x > 5/2.
```
For L<p<=2L the exact number of admissible gap residues is max(1,min(3p-4L,p-2 floor(L/2))); above 2L it is p-2 max(0, floor(L/2)-p+2L+1). Each allowed z counts two residues, and a=0 contributes the extra one. The CRT product and the PNT integral are justified by the same [short-interval endpoint truncation as in the split-phase asymptotic](https://github.com/eliottcassidy2000/math/blob/5cda1de64144119033b9d5681fff1e740ca30102/research/erdos-gilbreath-two-arc-wheel-residual-entropy-constants.md). The shared-phase requirement therefore costs exp(-(0.3719059...+o(1)) L/log L) relative to separate phases after imposing the same treatment of 3. This comparison concerns gap projections, not the number of eligible start residues.
