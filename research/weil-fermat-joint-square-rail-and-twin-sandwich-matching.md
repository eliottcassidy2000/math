# Joint square tests on a marked rail: the exponent is 2^(−L)

The [two-sided marked rail](https://github.com/eliottcassidy2000/math/blob/4eddda5375d4a48eedb312faa3fa6fa26fc236c4/research/heraclitus_fermat_offset_bott_wedge_two_sided_collatz_rail_20261215.md) admits j forward and k backward two-halving steps when D=4^j 3^k divides the present parameter h. Its square-root sieve applies the square test only to h. Here is a sharper bound if one *requires* a square witness at every marked offset on that rail. Fix L=j+k+1. In a window of length H, uniformly in the Fermat rung and window position, the number of joint candidates is
```
O_L(1+(H/D)^(1/2^L)).
```
This is a test for a proposed common orbit of certificates. It does not assert that a single genuine spinor follows the rail or that there is any second orientation.

## Roots can touch, but cannot close a chain

Take h=D u, so the chronological offsets along the rail are a_i u, with a_i=3^i 4^(L−1−i), 0≤i<L. For F=N=M²+1 set
```
f_i(u)=1+2M a_i u−a_i²u².
```
At an odd prime p not dividing 3N and with ord_p(3/4)>2(L−1), each f_i has two distinct roots over the algebraic closure, r_+/a_i and r_−/a_i with r_±=M±√N; r_+r_−=−1. Each sign's root list is internally distinct. If opposite lists meet then r_+/r_−=(3/4)^d for a unique signed integer d in [−(L−1),L−1]. Uniqueness follows from the order bound, and d≠0 since the two roots are distinct. Every cross collision therefore shifts the marked index by that **same nonzero d**. No nonempty subcollection of the quadratics has square product: its largest or smallest index has an unmatched root in the relevant direction. This proves the needed nonsquare property even when some pairwise resultants vanish. Removing every prime dividing those resultants instead would introduce an uncontrolled rung-dependent loss.

Expand the product of L square indicators, first using (1+χ_p(f_i))/2 at each position and then correcting the at most 2L zero residues. The [Weil character sum bound](https://pmc.ncbi.nlm.nih.gov/articles/PMC1079093/) for every nonempty subset product gives
```
ν_p = p/2^L + O_L(√p).
```
Primes of small order for 3/4 belong to a finite set depending only on L (they divide some 3^d−4^d, 1≤d≤2(L−1)); omit p≤a sufficiently large L-dependent constant as well. The p dividing N have bounded total log(p)/p by the [single-offset calculation](https://github.com/eliottcassidy2000/math/blob/955b63ff93a590b4f54ed82058b7586ad4dd8fa0/research/weil-fermat-offset-square-root-sieve-and-seven-bott-table-bands.md). For the remaining primes,
```
∑_(p≤Q) log(p)/ν_p = 2^L log Q + O_L(1),
```
since the errors in 1/ν_p are O_L(p^(-3/2)). Apply [Gallagher](https://www.impan.pl/en/publishing-house/journals-and-series/acta-arithmetica/all/18/0/97714/a-larger-sieve) to u in its window of length X=H/D. Taking Q a sufficiently large L-dependent constant times max(1,X^(1/2^L)) gives the bound. All constants may grow with L; this is not a uniform estimate for arbitrarily long rails as H varies.

## Same rail, different obstruction: the twin sandwich

The two signed table moduli at stage i are 8a_i u−1 and 8a_i u+1. At any p∤6, asking both to be local prime units at every stage excludes exactly
```
2 min(L, ord of 3/4 in F_p^×/{±1})
```
residues of u. The forbidden points are the two signs of (8a_i)^(-1); after quotienting by the common sign the contiguous exponents visit a single cyclic interval. A prime equal to an actual flank is a separate small exception when interpreting the local unit test as necessary primality. The archived [2,4,8 versus the live center 6](https://github.com/eliottcassidy2000/math/blob/3fe2d99b5eacf64aae9cfa7ba5832e7bdce1a3a6/05-knowledge/results/twin_sandwich_2468_tetrahedral_gate_20261209.md) explains why the prime 3 must be given its own physical slot; the local factor at 3 is not a transition inside the unit group above. Quadratic full-row loss and twin-sandwich forbidden roots are separate observers even on the same marked rail.

The wedge's CRT sign test can be written as a two-channel contraction: multiply the local availability for each *fixed* sign and only then sum the plus and minus channels. On the one-hot local inputs, the compatibility table is the identity matrix of rank two over every field. Thus a rank-one scalar read cannot replace the common sign in a linear contraction, including at 21 where the two local signs are opposite. This is the marked intermediate-coordinate issue of the [9/4 tensor separation archive](https://github.com/eliottcassidy2000/math/blob/3fe2d99b5eacf64aae9cfa7ba5832e7bdce1a3a6/05-knowledge/results/integral_tensor_leg_separation_marked_smith_seam.md), not a derivation of its asymptotic exponent. Squaring the normalized rail coefficient gives 9/16; raw one-halving squared gives 9/4 by a different choice of normalization.
