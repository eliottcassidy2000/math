# A support-only periodic monoid cannot entangle its prime labels

**Status:** PROVED; FINITE-EXACT check of the smallest two-prime example. This is an exact classification within a specified class of affine monoids, not a restriction on all geometric Frobenius actions.

The [prime-selective Frobenius chart](fermat_f1_prime_selective_frobenius_charts_weil_20261210.md) used a union of independent prime filtrations. Is that choice just convenient, or is it forced by this setup? It is forced, even if the input residue masks are initially arbitrary and no valuation monotonicity is postulated.

## Classification

Fix M≥1. Suppose S⊆N^r×N contains all (b,0), and membership of (b,n) depends only on F=supp(b) and n mod M. Then S is an additive monoid if and only if there is a unique family d_F|M with
```
(b,n)∈S  ⇔  d_F | n,
F⊆G  ⇒  d_G | d_F.
```
Indeed, fix a squarefree b of support F. Adding any two monomials with that same support leaves the support F. The set A_F of accepted residues contains zero and is closed under addition, hence is a subgroup of the finite cyclic group Z/M (positive multiples of any accepted element give its inverse). Therefore A_F consists of the multiples of a unique divisor d_F of M. Adding transverse coordinate steps shows A_F⊆A_G when F⊆G. Conversely divisibility makes each residue sum acceptable on the union support, because d_(F∪G) divides both source divisors.

Thus each support has one box of accepted valuation labels: v_p(n)≥v_p(d_F) independently at every prime. Conversely these prime thresholds give independent decreasing simplicial filtrations Δ_p,j={F : v_p(d_F)>j}. For general n the missing supports are precisely the union of the corresponding Δ_p,v_p(n). In particular a chart that admits a support at residues 2 and 3 mod 6 but rejects residue 1 cannot be additive: 2+2+3=1 mod 6, and repeating a support does not change it. This also rules out attempted exceptions at the prime 2 without any separate carry argument. The least common residue period, even across all supports, is exactly d_empty: the empty support requires this period, and every other divisor divides it.

If d_full=1, the group is the full integer lattice and saturation is the orthant. The finitely many generators can be taken as the transverse steps, (0,M), and one squarefree support monomial for each accepted positive residue/support. Other exponents come from adding steps and periods. The method permits coupled Čech cohomology: cochains come from the union of the prime complexes and cohomology need not be the sum of the separate cohomologies. The restriction is on acceptance of one support mask, not on the resulting maps.

## Closed formulas for the scalar observations

With x recording the r transverse degrees and t the last degree, the Hilbert series of the additive normalization quotient, when d_full=1, is
```
Σ_F [∏_(i∈F) x_i/(1−x_i)] [1/(1−t) − 1/(1−t^d_F)].
```
Indeed the transverse factor records exactly F; the last factor removes its admitted multiples. In characteristic q write d_F=q^a d′ with q∤d′. For n>0 representing a hole on F, its first Frobenius killing time is infinite if d′∤n, and otherwise exactly a−v_q(n)>0. Multiplication by q preserves all prime-to-q divisibilities and increments precisely the missing q-depth. This formula measures monomial holes, not the induced Čech map. If d_full=1, the set where the ring fails F-purity is exactly the set of prime factors of d_empty, by the exponent projection and principal-ideal obstruction in the preceding note.

As a finite cross-check, for M=6 and r=1 there are 32² possible pairs of residue masks containing zero, one pair for the empty support and the singleton. Exhaustive addition accepts exactly nine, matching the nine ordered divisor pairs d_singleton|d_empty|6. Four have d_singleton=1; the other five do not have full group in the original vertical lattice.

The [bipartite mixed cover](https://app.slack.com/archives/C0CR5PHT4LR/p1796905663300939) and [compatible gcd faces](https://github.com/eliottcassidy2000/math/commit/db20ea1223a4d6b5aa867f26bd9e5d6b29266f7a) suggested asking where a prime-label separation is forced rather than merely convenient. In this monoid it is the subgroup property of a fixed-support residue fiber, not an implication for the covering problem.
