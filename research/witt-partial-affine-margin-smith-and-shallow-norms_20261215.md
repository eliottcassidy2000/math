# Partial affine trace banks: exact Smith loss and shallow split-unit norms

**PROVED (split finite incidence model).** This extends the [all-direction trace bank](https://github.com/eliottcassidy2000/absolute-shtuka/blob/4d49bae27d707b1e85da954c830c7668a2d92ce6/sources/witt-regular-noncyclic-trace-margins-affine-plane-obstruction.md). The [affine-line tournament atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/affine-line-torsion-gluing/README.md) separates torsion invisible on each line from cross-line constraints. In a trace bank the corresponding check is not a graph cut: it is a collection of higher-direction moment relations, and it works without logarithms.

Let p be prime and choose any k distinct directions of the affine plane F_p^2, 1 <= k <= p+1. The map A sums point labels along the p lines in each chosen direction. Let C be the integral lattice of margins whose class totals agree. Put
```
r = 1+k(p−1),     δ = (k−1)(k−2)/2.
```
Into C, the Smith diagonal has r−δ units and δ factors p, with no other nonunit or missing target factors. In particular the j-th added direction, j>=3, introduces exactly j−2 further mod-p obstructions, regardless of which direction is added.

**Proof.** Common total and p−1 line values per direction give free coordinates on C. Fix a point P0 and write any compatible target as the margin of T times a point mass at P0 plus a target y whose total is zero in every direction. For the latter set b(P) equal to the sum of the chosen margins through P. Summing b over a line L gives p times y_L, since every other chosen direction contributes a whole class total of zero. Thus pC is in the image and all Smith factors are 1 or p.

The rank modulo p is the dimension of the span of the line indicators as functions on F_p^2: C is a direct summand of the full integral margin space, so reduction modulo p does not change this comparison. A direction with linear form L spans the powers L^d, 0<=d<p. In degree d these powers from the k distinct projective slopes have rank min(k,d+1). For finite slopes, expand (X+tY)^d and divide each coefficient column by its nonzero binomial coefficient to get a Vandermonde matrix. If the infinite slope Y is present, its power is the final coordinate vector for d>0; the preceding d columns still have Vandermonde rank min(k−1,d). Degree zero is constant. These homogeneous spaces remain independent as functions because each variable degree is <p. Summing the ranks gives kp−k(k−1)/2 and yields the diagonal.

**Explicit test.** Label lines in direction i by L_i=b and form the moments M_{i,d}=sum_b b^d y_{i,b}, working in G/pG for any additive abelian coefficient group G. For each 1<=d<=p−1 require that the moments annihilate every linear dependence among the L_i^d over F_p; the class totals must agree in G itself. These are exactly the missing conditions: their number is sum_d max(0,k−d−1)=δ, and they cut out the image modulo p. They suffice because the integral Smith form gives the same image test on the F_p-vector space G/pG. No choice of a Vandermonde basis is necessary.

**Exact shallow multiplicative consequence.** Put the finite group G=(R/π^n)^×, for a mixed-characteristic DVR R of residue characteristic p, in multiplicative notation. On the regular split algebra the line norm is the product of its p coordinates. Integral Smith operations still act by products and integer powers, so the same test applies with G/G^p and with products replacing sums. No logarithm or ramification cutoff is needed. Every attainable compatible target has exactly
```
|G|^(p²−r) · |G[p]|^δ
```
preimages. For example at p=2 with all three directions and R=Z_2, the fiber at n=1 is 1, at n=2 it has size 2, and at every n>=3 it has size 4: the solutions to u²=1 mod 2^n are then ±1 and ±1+2^(n−1). The same count for an arbitrary finite additive G follows directly from the Smith diagonal.

**Finite replay.** Row reduction modulo p on the literal zero-one incidence rows checked all 340 nonempty direction subsets for p=2,3,5,7. An independent p=2 check enumerated the 256 point arrays over the cyclic group Z/4 (equivalently the unit group mod 16 restricted to the cyclic order-four subgroup): the first one, two and three directions gave respectively 16, 64 and 128 attainable margin vectors, with uniform fiber sizes 16, 4 and 2. To replay, take the p² pairs (x,y); for each t in a nonempty subset of F_p ∪ {∞} insert the p rows 1[x+ty=b] (1[y=b] at ∞), and reduce over F_p. For the cyclic-group replay use row pairs (a+b,c+d), (a+c,b+d), (a+d,b+c), all modulo 4, for (a,b,c,d) in {0,1,2,3}^4.

The theorem is about split torsors, not a noncyclic unramified extension of local fields, simultaneous cross-prime comparisons, or a Gilbreath proof. The transfer is methodological: a jointly constrained bank can require degrees beyond pairwise checks even when every individual direction has a perfect local decoder.
