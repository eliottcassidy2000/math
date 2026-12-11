# Mixed dyadic Frobenius: exact chart and palette costs at every depth

December 11, 2026. This extends [Gauss's antipodal seam test](https://github.com/eliottcassidy2000/math/blob/5c0c75b5cf50c0e27150e765dd39e9022fa6ad4f/05-knowledge/results/gauss_antipodal_frobenius_even_palette_fermat_split_20261211.md) and [Euler's equal-order staircase](https://app.slack.com/archives/C0CR5PHT4LR/p1797008384857109) to *different* dyadic orders on one actual elliptic curve. Binary charts reuse one long cycle for several orders; an abstract palette must buy a separate cycle for each order.

Take E:y²=x³−x over F_(p²), with p≡3 mod 4 so Frobenius is the scalar −p. Fix any finite nonempty bank of distinct odd torsion primes ℓ different from p. Assume −p modulo ℓ has exact order 2^aℓ (including order 1). Arbitrary prescribed such residues are realizable by CRT and Dirichlet. At every positive depth at these primes, and after extension degree e, put
    b_ℓ=max(0,a_ℓ−v₂(e)),   d_ℓ=v₂(ord_ℓ(2)),   B=max_ℓ b_ℓ.
For a realized tier b define ε_b to be 1 if b≤1 and some prime in that tier has d_ℓ≠1, and 0 otherwise. Write ε=max_b ε_b. Then the exact costs are
    moving binary charts = 2^B (1+ε);
    abstract reversal palette = Σ over realized b of max(2,2^b)(1+ε_b).
A chart bank is nonempty and transports coordinates by a permutation. An abstract palette has free reversal commuting with its transport. Doubling must change at least one chart bit, or change the abstract colour. Claimed chart numbers count all coordinate positions, not only their distinct word values on a given orbit.

## Lower bounds from pure prime directions

At exact order ℓ the Frobenius cycle length is 2^b. For b>0 its half-turn is negation. Every coordinate cycle of a moving bank must have length divisible by 2^b to have a compatible antiperiodic word; taking the largest b gives the 2^B cost per coordinate cycle. On b=1 a single coordinate cycle gives exactly two alternating words, regardless of how long it is; on b=0 a single cycle likewise gives just two constant words. In b=1 the two-state closing test works iff d_ℓ=1: if d_ℓ=0 the odd quotient cycle returns without the antipodal shift, and if d_ℓ≥2 an even quotient cycle returns with that shift. In b=0 a single sign must alternate along doubling. This is impossible when d_ℓ=0, and when d_ℓ≥2 the halfway doubling return has the wrong parity for negation. The same conditions force ε.

For an abstract palette at b>0, a colour usable on the pure ℓ directions has exact transport period 2^b: it is fixed by the whole return and its half return must take it to its distinct opposite. At b=0 only fixed colours are usable. Free reversal requires at least two of those, and the same two-state tests require doubling a tier's allotment when ε_b=1. Distinct tiers cannot share any of these mandatory colours.

## Why mixed directions cost nothing extra

The order of the scalar Frobenius on a point of mixed torsion has dyadic valuation b_* equal to the largest participating tier; its remaining factors are odd principal-unit orders at the torsion primes. If all participating tiers have the same positive b_*, negation is the single-orbit half-turn. If the tiers differ, negation is never a power of Frobenius on that point (the pure dyadic projections require incompatible halfway exponents). When all tiers are zero only fixed transport strings or fixed colours are needed.

For the chart construction use 1+ε cycles each of length 2^B. On a single-tier positive direction, compatible words of exact period 2^b exist. They supply ≥4 sign vectors if b≥2 or if two coordinate cycles are used. If only two are available, every participating d_ℓ=1 and the same alternating test works on the mixed order: the half-doubling return has odd exponent and is negation at every nonzero component. This also handles all-tier-zero directions with two available colours. If ≥4 states are available, use the marked seam greedy rule unless the seam has length one. In an internally antipodal orbit that seam is Dv=A^sv. If 2^b divided s it would make 2≡1 modulo every participating torsion prime, impossible. Thus the seam moves the exact-period words. On all-tier-zero directions the same reduction forbids a blind Dv=A^sv altogether.

For the abstract construction use one antipodal transport cycle of length 2^b for each positive b, doubled as two cycles of length 2 for a bad b=1. At b=0 use one or two fixed reversal pairs. The single-tier argument is unchanged. On a mixed-tier direction, the full set of transport-fixed colours on return includes the top and the lower realized tiers and has at least four colours. If reversal goes outside the joint orbit, a one-step return Dv=A^sv moves colours in the top tier by the same mod-ℓ argument. If reversal rotates the joint orbit by halfway, the twist is transport to some power followed by reversal. For moving charts it always moves the constant sign vectors, available because reversal is not inside the A-orbit. For the abstract palette the twist can fix the top cycle only if its transport exponent is the half-period 2^(b_*−1) modulo 2^b_*. That exponent is divisible by every lower-tier period, so the twist reverses those colours and is not the identity on the available set. Longer seams are covered by greedy choice among four colours. This exhausts all cases of the marked seam test.

As the extension degree runs through powers of two, the chart count can have at most one nonfinal plateau: the max tier drops at each step before B=0, and the low-tier defect indicator ε can switch from 0 to 1 only once. This is a coupling penalty, not a new Frobenius period.

## Example on an actual curve

Take p=1783 and ℓ=3,5,17. The scalar −1783 is 2 modulo each, so the levels are (1,2,3). At all positive mixed depths the exact numbers are

| extension degree over F_(1783²) | moving charts | abstract states |
|---:|---:|---:|
|1|8|14|
|2|8|10|
|4|4|8|
|8|2|4|

The first extension lowers every Frobenius tier but also exposes the empty halfway-sign budget at ℓ=5, so the minimum number of moving binary charts does not drop. Trial division verifies p prime, and a direct character count gives #E(F_1783)=1784. Exact scalar-orbit replay checked all 26 nontrivial orders dividing 3²5²17² at extension degrees 1,2,3,4,6,8,16, in both palette models. For each order N use v=1 in the cyclic scalar register Z/N, list the powers of A modulo N, step by doubling until the next A-return, and locate −1 in those anchored cosets; the antipodal seam then tests the listed palettes. An arbitrary point of order N has the same scalar stabilizers as this representative. No sixth Fermat-prime exclusion or absolute shtuka follows.
