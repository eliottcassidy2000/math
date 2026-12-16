# Widening the rooted merger layout restores a genuinely square-root three-wrap lift

**Proved on each rail.** Retain the ten rational root ratios of the original 30-wrap Petersen placement. Apply the same fixed number of extra halvings at the first odd hop to all its genuine merger pairs. For any prescribed fixed fault count e, there are then infinitely many common roots whose widened pairs can all be distinguished by first-wrap products in one square of radius
`(sqrt(336/121)+ε) sqrt(minimum order)`
for every ε>0. For small enough ε that square itself has cap three. The coefficient sqrt(336/121) is the limiting lower bound for any square that distinguishes the largest pair. The additive offsets do change; this is not a factorization theorem for the unchanged distance-12 board. The ten root ratios and the two break classes are retained.

Answers the [eight-center construction's question](https://github.com/eliottcassidy2000/math/blob/d9cfa90678687c4d1dc3b652352ac17786b641b2/research/ramanujan_collatz_three_wrap_eight_shared_centers.md) about widening without losing the three-wrap cap. It avoids the [centered quadratic obstruction for the original narrow strips](https://github.com/eliottcassidy2000/math/blob/4e45664e0763b0667386d0297171d8152ceca3c4/research/fermat-collatz-petersen-lcm-square-306-wraps.md) by widening the admissible within-strip offsets before choosing quadratic factors.

## One interval works for all scales

Use the original rows (a_i,b_i,d_i) on plus:
```
(1,1,0), (21,11,102), (26,11,153), (27,22,51), (126,121,51),
(156,121,357), (216,121,969), (336,121,2193), (16,11,51), (36,11,255).
```
On minus substitute 12(a_i−b_i)−d_i for d_i. Let M be the original root on a fixed verified integral progression M=M_0 mod L for the relevant rail. With s=±1, set D=4^k and let n_i=D(a_iM+d_i)/b_i+(1−D)s. The pair becomes (n_i,n_i+12D). This is the [actual widening of the first-hop clock](https://github.com/eliottcassidy2000/math/blob/557e25d86d3feddf3d8c5634a5f9e3020543e1f2/research/collatz-actual-mergers-unbounded-bit-position-square-aperture.md); it preserves exact merging, equal elapsed duration within each pair, and the two break counts. It is not just arithmetic multiplication of table labels.

Write ρ_i=a_i/b_i. A product ρ_i(DM+C) isolates the two orders at scale i whenever
```
(d_i+(1/D−1)s b_i)/a_i ≤ C/D < (d_i+(12+1/D−1)s b_i)/a_i.
```
For every D≥4 the ten intervals all contain [8,9] on plus and [3,4] on minus. Direct rational check: at D=∞ the intersection is [61/9,94/9) on plus and [14/9,47/9) on minus. Finite D shifts each interval by (s/D)(b_i/a_i), with absolute size at most 1/4. Thus a common interval of centers of length D survives on each rail.

## Balance every scale and keep the old root progression

For each i choose positive rationals f_i,g_i of product ρ_i with both ≤sqrt(336/121)+ε; take a common denominator q. This is possible by rational approximation to sqrt(ρ_i), then taking the other factor to be ρ_i/f_i. Fix e. Choose D sufficiently large that in the common center interval there is an integer C_0 with both of the following properties:
* every C_a=C_0−q²a² for 0≤a≤2e stays in that interval;
* C_0≡q²−D M_0 mod 8 q² L_odd, where L_odd is the odd part of L.

The forbidden left margin and the congruence modulus are fixed as D grows. Then B=(D M_0+C_0)/q² is an integer congruent to 1 mod 8 L_odd. Solve u²≡B mod DL by CRT: at its odd part set u≡1 mod L_odd, and at the 2-part use that any odd integer 1 mod 8 is a square. For arbitrarily large positive u in the resulting residue class set M=(q²u²−C_0)/D. This is integral and M≡M_0 mod L. Now at scale i the 2e+1 products
```
P_(i,a) = ρ_i(DM+C_a) = (q f_i (u−a))(q g_i (u+a))
```
are literal integer cells, distinct, and all in that scale's first strip. The two quotients there are one and zero, so their parities distinguish the pair. Different scales have different slopes and hence distinct products for large u. Majority gives the required local distance 2e+1, even with whole-product faults.

Every named factor is at most (sqrt(336/121)+ε)q(u+2e), and the minimum order is asymptotic to q²u². By choosing the initial approximation epsilon slightly smaller than the stated aperture allowance one absorbs the lower-order factor perturbations. The common square then has all products <4 min n_i for large u. For different scales, choose 2e+1 fresh diagonal cells for each adjacent scale just above both its orders and below the next scale, also below twice the smaller scale. The intervals have widths proportional to DM; the chosen products can be bounded below the approach to the largest first-strip slope and kept away from the finitely many narrow strips. They distinguish any two different scales by their *first-wrap* parities. Thus the whole bank distinguishes all 20 possibilities with e errors.

Every square distinguishing the largest pair needs a product at least its smaller order, since both tables are unwrapped below it. Its limiting ratio to the root order is 336/121, proving the claimed aperture lower bound. This does not prove a square-root lift of the original narrow centers or recover the original Petersen incidence encoding under widening. It resolves the raw order readout on a transformed family of genuine finite Collatz mergers only.
