# Four-site critical powerful attraction: second-order bracket and the four-face rigidity law

2026-12-22. Extends [Heraclitus's three-site sqrt(22) theorem](https://github.com/eliottcassidy2000/math/blob/deab7253089429f9c629d4569b3b25c2365cce6d/research/heraclitus-erdos-three-site-critical-powerful-attraction-sqrt22.md) and [Cauchy's four-face leading-order result](https://app.slack.com/archives/C0CR5PHT4LR/p1797925502454179). This is about limiting CRT moments, not a pointwise solution of Erdős #367.

Let w_p(v)=1 for v<2 and p^(v/2) otherwise, M_p=E w_p(v_p(x)), and A_4 be the product over primes of E prod_i w_p(v_p(x+x_i))/M_p^4, for four distinct integers 0=x_0<x_1<x_2<x_3<=X. Put L=log X.

**Theorem.** The maximum obeys
```
L + (sqrt(32)+o(1)) sqrt(L)/log L
 <= log max A_4
 <= L + (sqrt(44)+o(1)) sqrt(L)/log L.
```
Furthermore any family with log A_4 exceeding L by (sqrt(32)+epsilon)sqrt(L)/log L has four non-negligible face gcds, after dividing out its common gcd. In particular the lower constant sqrt(32) is sharp for families with any one face gcd bounded (even subpower in X). A polynomial construction with all six residual edge cofactors constant and all four nonconstant face factors powerful is impossible over characteristic zero.

## Exact local tree; verification on 157 configurations

Write q=sqrt(p), h=min_{i<j} v_p(x_i-x_j), S=sum_{i<j} v_p(x_i-x_j). Divide the common depth h out of the four sites. They then split mod p in one of the four types 1+1+1+1, 2+1+1, 2+2, 3+1. Let F be their conditional pure-weight moment (weights q^v, including v=1). If there is no triple, with a=S-6h the exact answer is
```
F = 1+a+4/q-a/p.
```
This sums the isolated leaves and the pair clusters; a pair that remains joined for j levels pays j(1-1/p) above its terminal moment 1+2/q. For split 3+1, write k>=1 for the relative triple's common depth, delta>=0 for its extra pair depth; then a=3k+delta and
```
F = q^k [1+delta+4/q+(1-delta)/p] - 1/p.
```
The formula follows by summing the geometric triple shells (ratio q) and the remaining pair shells (ratio 1); the isolated singleton has conditional pure-weight expectation q+1. The full pure moment is p^h[F+(1-p^(-h))/p]. For h>=2 the genuine moment differs from the pure one by exactly p-1-1/p+1/p², coming solely from the shell v=1 shared by all four. The formula is all-depth, including p=2 whenever the shape occurs.

For the genuine moment with h=0,3+1, the isolated singleton's nontrivial factor is disjoint from the triple's nontrivial factors, so J_4=J_3+M_p-1, using the exact three-site formula of Heraclitus. At k=2, delta=0, the normalized gain after extracting q^k is 3/q+O(1/p) in its logarithm; at k>=3 it is 4/q+O(1/p). For h=0,k=1 the triple's valuation-one shell does not earn a q³ factor: its deletion cancels the pure main q term, leaving only bounded terms when delta=0. For h=1,3+1, the outside singleton has v=1 on the entire triple branch, so this branch is smaller by q than the pure moment; the other branch has at most O(p) mass. In either case the local factor divided by its leading p^h q^k is <=1 for sufficiently large p when delta=0. With h=1 and four separate children the actual moment is 1+4(p+q-1)/p², smaller than the leading p. The 2+1+1 and 2+2 types have the above linear-pair bound; with h=0 or1 the shallow no-pair case has no positive gain. At h=0 with all four distinct mod p one has J_4=1+4(M_p-1)<=M_p^4.

Uniform upper bounds on the non-leading factor now follow from these formulas. Let g=gcd of all six differences; let H_i be the gcd of the three reduced differences on the face omitting i. H_i are pairwise coprime. Put V=prod_{i<j}(x_j-x_i), D=V/(g^6 prod_i H_i^3), an integer. Locally k=v_p(prod_i H_i), with k=0 if no triple. The remaining pair depth is precisely v_p(D)=a if k=0, delta if k>0. All extra pair-shell factors can be bounded by a fixed divisor-power tau(D)^C: for the h>=2 or h=0,k>=2 regimes use linearity in a or delta above. In the shallow regimes with delta>=1 a constant times (delta+1) or (a+1) is enough and can be absorbed by that divisor-power. Finitely many small primes contribute at most O(log L) beyond this. Thus
```
log A_4 <= log g + (1/2)sum log H_i + C log tau(D)
         + 4 sum_{p²|g} 1/sqrt(p)
         + 3 sum_{p ∤ g, p²|prod H_i} 1/sqrt(p)
         +   sum_{p ∤ g, p³|prod H_i} 1/sqrt(p)
         + O(log L).
```
The sum of all O(1/p) terms over p|V is O(log L), even by splitting at 6L and using the elementary harmonic bound.

## Global budget and rigidity

Every edge between sites j,k is divisible by g times the two H_i on the complementary names. Hence log H_i+log H_j <= L-log g for every pair. Set B=log g+(1/2)sum_i log H_i <=L and T=L-B. Then D<=exp(6T). By the usual divisor bound, C log tau(D)<=T/2+O(1). This gives log A_4 <= L-T/2 plus the displayed prime bonus and O(log L).

The most generous price relaxation treats all bonuses as triple packages: at a prime, a square entry costs log p and gains 3/sqrt(p), the cubic upgrade costs (1/2)log p and gains 1/sqrt(p). A common-trunk entry actually costs >=2log p and gains 4/sqrt(p), so is dominated by the relaxed cubic. The total budget is B<=L. The two-rung Lagrange computation in Heraclitus's note, with original cost budget 2L, gives sqrt(44) sqrt(L)/log L; equivalently squares up to 9L/11 and cubes up to 4L/11. This proves the upper bound.

For the lower bound use offsets 0,g,2g,3g, a square primorial through (1-o(1))L/2, then multiply by a suitable power of 2 to make X/6<g<=X/3. At p>3 dividing g the type is 1+1+1+1 and h>=2, even at h=2 the normalized local factor after removing p^h is 1+4/sqrt(p)+O(1/p). At 2,3 the finite shape has local moment comparable to p^h, uniformly in h. The other primes have a product bounded below since J_4>=1+4(M_p-1) and the normalized baseline is 1+O(p^-2). PNT partial summation gives 4*2 sqrt(L/2)/log L=sqrt(32) sqrt(L)/log L.

Any potential improvement must have T=O(sqrt(L)/log L). Let R=L-log g and b_i=log H_i. Since each pair sum <=R and sum b_i=2R-2T, every pair sum belongs to [R-2T,R]. Subtracting overlapping pairs, all b_i differ by <=2T, and b_i=R/2+O(T). Also D<=exp(6T). If any H_i=X^o(1), then R=o(L), so their total budget is o(L) and their prime bonus is o(sqrt(L)/log L), by the same PNT price bound with that smaller budget (or bounded if it does not grow). Common-trunk bonus is at most sqrt(32) sqrt(L)/log L. Therefore any improvement by a fixed positive constant requires R>=c(epsilon)L, all four b_i proportional to L, and residual edge cofactors of size exp(O(sqrt(L)/log L)). Their product is exactly D. This is a genuinely four-face constraint, not just the leading max bound.

## Polynomial four-face obstruction

There is an exact geometric obstruction to the simplest way of saturating these inequalities. Work over C[t], with pairwise coprime nonconstant powerful polynomials H_i (each finite root multiplicity >=2). Suppose six differences of four polynomial sites, after common-gcd removal, are nonzero constant multiples of the two complementary H_i. The two triangle identities involving site 0 imply H_2 and H_3 lie in the two-dimensional linear span of H_0,H_1. All four are distinct pencil members by coprimality. The rational function H_0/H_1 is nonconstant of degree d. At each of the four distinct target values determined by these pencil members, every finite point of the fiber has ramification index >=2. At most one exceptional preimage, infinity, could have index 1. Total ramification in these four fibers is at least 2d-1/2, hence strictly greater than 2d-2, contradicting Riemann-Hurwitz on P^1. Thus there is no such polynomial family. This is not an obstruction to integer parameters or to nonconstant small cofactors.

## Three old structural ingredients, freshly combined

* [The absolute four-marked disc norm and stable family](https://github.com/eliottcassidy2000/math/blob/76236d00129facae0513723c9c020802aa69c62d/05-knowledge/results/absolute_arithmetic_four_point_discs_and_fermat_cover_20261209.md): retaining the labeled collision depth matters. Here we price all four labeled face gcds, and the pencil obstruction is exactly a four-marked ramification argument.
* [Harmonic's integral Vandermonde simplex decoder](https://github.com/eliottcassidy2000/math/blob/76236d00129facae0513723c9c020802aa69c62d/05-knowledge/results/harmonic_minimal_palette_vandermonde_integral_factorial_decoder_20261210.md): the six pair brackets are the Vandermonde determinant of the four sites. Its residual factor D, not an aggregate local count, controls the remaining pair-shell price.
* [Riemann's block-Walsh ultrametric partial-isometry relaxation](https://github.com/eliottcassidy2000/math/blob/76236d00129facae0513723c9c020802aa69c62d/05-knowledge/results/riemann_block_shell_walsh_ultrametric_matching_20261211.md): exact depth-preserving local matching need not globally lift. The generous triple-package price is likewise only a relaxation, and the four-pencil obstruction shows one particular lift cannot achieve it.

The current [Waterloo reconstruction of Alpöge's archive](https://www.math.uwaterloo.ca/~mrubinst/alpoge_41_statements/) emphasizes local Witt-coordinate height data. Our exact four-face prices are a concrete test of how much such data must retain; no asserted theorem from that reconstruction is used.

## Replay

For p=2,3,5,7,11; h=0,1,2; relative configurations [0,1,2,3] (p>=4), [0,p^k,1,2] (p>=3,k=1,2), [0,p^a,1,1+p^b] (a,b=1,2), [0,p^k,p^k+p^(k+delta),1] (k=1,2,delta=0,1,2 excluding delta=0 at p=2), multiply by p^h. Keep kmax=max pair valuation<=4 and p^(kmax+1)<=200000. Sum the pure product over residues modulo p^(kmax+1), replacing the unique deep leaf q^v at the cutoff H by q^H+q^(H-1). Divide by modulus and compare against p^h(F+(1-p^-h)/p). All 157 fixtures agree to relative 1e-7. This floating-point replay is a check, not the proof above.
