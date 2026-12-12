# Matching reads need exactly k dyadic digits on 2k marks

The [rational matching inverse](https://github.com/eliottcassidy2000/each-problem/commit/6b85ee16e54887bea9c933b4930b79ec2adec589) covers all even orders, and [Hadamard's symmetric closed inverse](https://github.com/eliottcassidy2000/math/blob/78efc32753df6bbaae9e59285c112e9f785d89f9/research/balanced_split_matching_closed_inverse_dyadic_precision.md) gives sharp precision for many k. There is a denominator-free nonsymmetric inverse, which closes the precision question at **every k**.

For integer weights on the unordered balanced splits of 2k named marks, read the sum of weights crossed by each perfect matching. The full matching bank modulo 2^k recovers all weight parities, and modulo 2^(k−1) does not, even if the weights are binary. Moreover the integer row lattice contains 2^(k−1) times every coordinate unit, so the largest Smith factor is exactly 2^(k−1) and every Smith factor is a power of two.

## A local two-pair switch supplies the missing signs

A perfect matching M has multilinear transversal polynomial
```
P_M(X) = product_(ab in M) (X_a+X_b).
```
The coefficient at the monomial of a balanced half S is exactly the matching read row in the slot S|Sᶜ. Complementary halves have the same coefficient.

Fix the target split A|B and pair it across by any matching, writing its pairs (a_i,b_i) with a_i∈A. For any even subset J of pair indices let
```
P_J = product_(i in J)(X_a_i−X_b_i) · product_(i notin J)(X_a_i+X_b_i).
```
Its complementary slots agree because |J| is even. Every P_J is an **integral signed combination of full transversal polynomials**. Indeed pair up the indices of J and use, on each four distinct labels,
```
(X_a−X_b)(X_c−X_d)
  = (X_a+X_d)(X_b+X_c) − (X_a+X_c)(X_b+X_d).
```
Expanding the product of those independent switches leaves only disjoint plus pairs, i.e. full matchings. No averaged multiplicity or factorial division appears.

Now sum P_J over all even J. For any transversal of the fixed cross-matching, let ε_i be +1 if it selects a_i and −1 if it selects b_i. Its coefficient in the sum is
```
Σ_(J even) product_(i in J) ε_i
 = [ product_i (1+ε_i) + product_i(1−ε_i) ] / 2.
```
This is 2^(k−1) exactly for the halves A and B, and zero for all other transversals. Nontransversals are absent from all P_J by definition. Thus the signed sum of individual matching readings is exactly 2^(k−1) times the named split's weight. Read this combination modulo 2^k to get its parity. The construction works separately for every target split and avoids the precision cost of averaging over all matchings.

For the matching lower bound, compare the all-zero and all-one histograms. Every matching sees exactly 2^(k−1) unordered crossed splits, making their readings identical mod 2^(k−1). In particular the Smith exponent cannot be lowered. The coordinate-unit identities give the converse and exclude all odd Smith factors. For k=1 there is just one slot and one matching, so the same formula holds without a switch.

## Sparse inverse for one named split

This switch reconstruction also gives a different query count from the independently obtained [triangle contraction inverse](https://github.com/eliottcassidy2000/math/blob/d86972f0a56e2ce17832a4fcd44bd063921a13dd/research/balanced_split_matching_optimal_dyadic_triangle_recursion.md). Fix the pairing of each even subset J once. When |J|=2j, the j switches yield exactly 2^j full matchings, all with coefficient ±1. Across different J no resulting matching coincides: the set of original crossing pairs that were changed is exactly J. Within J the prescribed switch blocks identify the independent binary choices. Hence a single named parity can be read using
```
Σ_j binom(k,2j)2^j = [(1+√2)^k+(1−√2)^k]/2
```
distinct signed matching readings at the sharp k digits. This is a per-target upper bound, not a proof of optimal read count. It improves on 3^(k−1) for k≥3 without changing the dyadic precision. The construction requires only four-label switches, not factorial averages, and is genuinely nonadaptive once the target split is named.
