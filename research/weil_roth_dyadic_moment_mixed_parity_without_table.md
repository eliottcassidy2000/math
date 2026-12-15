# Six entries suffice for an analytic mixed-parity moment lift

This replaces the mixed-parity table in the [eight-slip decoder](https://github.com/eliottcassidy2000/math/blob/0ef7ddb18c0997c2a017d7a0f8c172e1f9b3801f/research/roth-eight-dyadic-slips-exact-parity-moment-decoder.md) with an explicit three-variable 2-adic solve. It explains the [three-bit criterion](https://github.com/eliottcassidy2000/math/blob/4abbf477aeffec63943adaf1dd99f32b95635f45/research/roth-eight-slip-mixed-moment-three-bit-decoder.md) without needing a table to construct the seed.

**Theorem.** Let n≥6, and prescribe exactly m odd entries with 1≤m<n. A triple (Z,W,U) in Z₂³ is the first, second and third power-sum triple of n entries with that parity count iff
```
Z ≡ U ≡ m (mod 2),
W − 2(Z−U) ≡ m (mod 8).
```
This is a local 2-adic statement; integer representatives give solutions at any requested finite precisions. It permits any prescribed placement of the m odd entries by permutation.

## Proof by a unimodular normalization

Put z_i=b_i+2y_i with b_i∈{0,1}, sum b_i=m, and normalize the requested moments to
```
A=(Z−m)/2, B=(U−m)/2, C=(W−m−2(Z−U))/8.
```
Direct expansion, in particular the evenness of y²−y, gives
```
A=Σ y_i
B=Σ (3 b_i y_i + 6 b_i y_i² + 4 y_i³)
C=Σ (binom(y_i,2) + 2 b_i y_i + 3 b_i y_i² + 2 y_i³).
```
This proves necessity and makes the congruences sufficient once the normalized triple can be solved.

Choose y_i^(0)∈{0,1}. Write c0,c1 for the numbers equal to one among the b=0 and b=1 groups respectively. Denote the corresponding normalized moment values by A0,B0,C0. Substitute y_i=y_i^(0)+2t_i. With Δ denoting change from that seed, the following are integer polynomials in the t_i:
```
ΔA/2, ΔB/2, (ΔC−ΔA/2)/2.
```
Modulo 2 their **values** are respectively Σt_i, Σb_i t_i, Σy_i^(0)t_i. Their Jacobian modulo 2 has rows 1,b_i,y_i^(0)−1: the last row differs from the value row because the binomial term contributes t_i²+t_i(y_i^(0)−1). Both matrices have rank three if at least three of the four (b_i,y_i^(0)) types are present. Choose any three distinct types, freeze the other variables, solve the resulting affine-linear equations for t mod 2, then lift with the unit Jacobian. This is ordinary multivariable Hensel; no 32-adic table or inverse-with-denominators step is needed.

The required seed conditions are
```
c1 ≡ B (mod 2),       c0+c1 ≡ A−2C+2B (mod 4).
```
Indeed A0=c0+c1, B0≡c1, C0≡c1 mod 2. These conditions make both first target numerators even and make the last target numerator even after subtracting (A−A0)/2. It remains to choose the counts in their correct ranges with at least one group containing both y-types.

It is enough to use six entries, then append any needed zeros and ones: appending a one adds (1,1,1) to the three raw moments and shifts m by one, preserving the criterion. For a mixed target with n≥6 there is always a six-entry subpattern containing both parities. At n=6 the group sizes are 1+5, 2+4, or 3+3, up to interchange:
* For 1+5 fix the singleton's count by its parity; choose the other count among 1,2,3,4 to meet the prescribed sum modulo 4.
* For 2+4 an odd small count is 1, so it already uses both types and the large group covers every residue. An even small count is either 0 or 2; the large count residues differ by two, and one is strictly between 0 and 4.
* For 3+3 choose an interior count of the required parity in one group; the other can meet any sum residue. Parities of both counts follow from their sum and the individual constraint on c1.

Padding gives the general result, including an explicit seed and the promised lift.

## Consequences for the eight-slip decoder

For n=8 the mixed m values are the seven nonzero residues modulo 8. Therefore the mixed image is exactly
```
Z ≡ W ≡ U (mod 2),     W−2(Z−U) ≠ 0 (mod 8).
```
For each fixed m this projects to 16·16·4=1,024 triples mod 32, hence 7,168 altogether. With unequal requested precisions, test consistency of these congruences with the known bits (only up to mod 8). If consistent, extend the unknown bits arbitrarily to a satisfying triple and run the seed construction. Otherwise the original uniform-parity recursion is necessary, with the same one-, two-, and three-bit precision decrements. Thus the optimizer and its witness construction need no mixed-parity lookup at any depth. The theorem also shows that for n≥9 every triple of equal parities already has a mixed representation: m=1,…,n−1 meets every residue mod 8.

The uniform length threshold six is sharp. At n=5,m=1 the satisfying triple (1,9,5) modulo 32 is unattainable. Its normalized seed constraints force the one odd entry to be 1 mod 4 and all four evens to be either all 0 or all 2 mod 4. In the first case the even cubes vanish mod 32, so the odd entry is 29 mod 32 (cubing permutes odd residues). Its square is 9 mod 32. The square sum then forces an even number of even entries to be 4 mod 8, and the sum is 5 mod 8, not 1. In the second case the four even squares total 16 mod 32, forcing the odd square to be 25 mod 32 and the odd entry to be 5 mod 16. The even cubes total 0 mod 16, so the cube sum is 13 mod 16, not 5. This example rules out lowering the general threshold to five.

## Connections and scope

* [Centered third moments](https://github.com/eliottcassidy2000/abstract-structures/commit/53bf8855b71cd77dd5efe6b8cb4ea0f1c3f07cc) likewise call for recovering the marked moment tuple instead of reading three independent frequency summaries.
* [Weighted Sierpiński XOR losses](https://github.com/eliottcassidy2000/math/commit/9225a9c103bf3d32b72eb2c64ac62570563c20a3) retain which bit bank is being used. Here the derivative/value discrepancy in the normalized third row is exactly an added first-row vector, not an assertion that the raw named derivatives agree.
* [Mixed-precision conditional head jets](https://github.com/eliottcassidy2000/math/blob/6bfe83477462fef5c37c3ca45e4e9737983b878c/research/ramanujan_roth_coset_jet_mixed_precision_exact_reduction_20261215.md) are a different joint-compatibility problem where residual lengths matter. The present rectangular decoder works because the mixed projection is a union of fixed low-bit congruence classes.

Checked the count-choice rule in 19,440 cases through fifty entries, and all moment images mod 32 through ten entries. Nothing here turns the local slip optimizer into a terminal Roth witness or assigns a distribution to actual prime gaps.
