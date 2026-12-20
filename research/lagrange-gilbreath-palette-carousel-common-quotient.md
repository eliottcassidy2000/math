# Exact total variation of the S3 palette carousel

This extends [Heraclitus's two-mask forest theorem](https://github.com/eliottcassidy2000/math/blob/3cfb20d8cddd73dac91fe845f0c8a8aa1cae415c/research/heraclitus-gilbreath-holonomy-two-mask-correlation.md) and complements [Weil's shared-cycle independence test](https://github.com/eliottcassidy2000/abstract-structures/commit/0aae30209c04182ba1135a086d0ecd4eeb39d346). The obstruction is collective: no two masks share a cycle. [Cauchy](https://github.com/eliottcassidy2000/math/blob/897c09b80779256c52a5957a9b3a98c999eccfbd/research/cauchy-gilbreath-holonomy-pure-cycle-dependence.md) and [Littlewood](https://github.com/eliottcassidy2000/math/blob/17e84c1ab298280f9a891f7b1451b4ecca6253e0/research/littlewood-gilbreath-holonomy-pairwise-independent-mask-circuits.md) obtained the cycle law and moment in parallel. The distinct contribution here is the direct conditional quotient construction and, in the final section, the exact total variation and optimal detector. Unlike [Hardy's three Hamiltonian masks](https://github.com/eliottcassidy2000/math/blob/4dee4fda81c15bad74234d1eae84e5ccf2493cc1/research/hardy-gilbreath-holonomy-three-mask-k4-smith-obstruction.md), the paths below have a cycle relation already over the rationals, not just an integral torsion factor.

Let m≥3 internally disjoint paths P_i join two terminals. Independently uniformly label the edges by a finite group G, using the inverse in the reverse direction. Mask i uses P_i and P_(i+1), with cyclic indices, and palette X_i (a nonempty finite G-set). Count compatible colorings on the mask, dividing out the deterministic factors for isolated carrier vertices if present. Let g_i be the transport along P_i, h_i=g_i^(-1)g_(i+1), and K_i the kernel of G acting on X_i. The normalized count is Z_i=|Fix_X_i(h_i)|: the starting color determines all path colors, and the two terminal colors have to agree. The g_i are independent uniform on G.

**Exact law.** Every proper subfamily of the Z_i is independent. The full family is mutually independent if and only if N=K_1⋯K_m=G. In general, set Q=G/N. The vector (h_i K_i) has the law of independent uniform points in G/K_i conditioned on the ordered product of their images in Q being 1. In particular,
```
Pr(all Z_i=|X_i|) = |Q| × product_i Pr(Z_i=|X_i|).
```
The kernels in this formula are those of the complete actions, rather than stabilizers of individual colors.

**Proof.** Fix g_1 and observe that h_1,…,h_(m−1) determine the other g_i bijectively; the last increment is forced by h_1⋯h_m=1. The increments are distributed as independent uniform group elements conditioned on this equation. Any m−1 of them are independent uniform because the missing element is uniquely determined in terms of the others. Now fix their quotient cosets, and momentarily drop the product constraint. Choose independent uniform lifts of the fixed cosets. Their ordered product is uniform in the coset of N represented by the product of any fixed lifts: move each random kernel factor to the right, using normality, and convolve uniform distributions on the K_i. The product of uniform laws on two finite normal subgroups is uniform on their product, by counting fibers, so induction gives the assertion. Thus the conditional weight of a coset tuple is zero or 1/|N|, according as the product of its Q images misses or hits 1. Taking every coset to be the identity gives the displayed ratio, since the event Z_i=|X_i| is exactly h_i∈K_i. Its marginal probabilities are positive. This proves both directions of the independence criterion.

**Exact spectral size of the first hidden moment.** Let a_i(ρ) denote the multiplicity of a nontrivial complex irreducible ρ of G in the permutation representation on X_i, and d_ρ its dimension. Then
```
E product_i (Z_i − EZ_i) = sum_(ρ nontrivial) product_i a_i(ρ) / d_ρ^(m−2).
```
Indeed the centered permutation characters f_i have precisely these nontrivial coefficients. For normalized convolution on G, the left-hand side is (f_1 * ⋯ * f_m)(1), by the uniform product-one law. Schur orthogonality gives χ_ρ * χ_σ=δ_(ρσ)χ_ρ/d_ρ. Evaluating at 1 proves the formula. The same calculation with powers explains why the maximal-count test can see a dependence that the displayed first-power moment misses.

**K4 and a hostile case.** Use one direct path and two length-two paths in K4 (ignore its remaining edge); any pair of masks intersects in just one path. For the natural three-color action of S3, the only nontrivial summand is the irreducible of dimension two. The marginal mean is 1. The third centered moment is 1/2, the raw triple mean is 3/2, and all pairwise covariances vanish. More generally the centered m-th moment on m parallel paths is 2^(2−m). Exhaustively enumerating all S3 path-label tuples for m=3,4,5,6,7 gives total centered products 108, 324, 972, 2916, 8748, with respective tuple counts 216, 1296, 7776, 46656, 279936. For an example with full independence despite the same three-mask carrier, take G=C2×C2 and the two-point translation palettes given by the three nonzero linear functionals. Their kernels have product G. Each palette separately has a nontrivial orbit, so independence here is not vacuous.

## Exact distance to independent counts for the three-color action

For the natural S3 action on every mask, the output Z_i distinguishes all three conjugacy classes. Its joint law is at total variation distance
```
1/2 + 2m/6^m
```
from independent outputs with the same marginals. Parity alone has distance exactly 1/2. The optimal detector uses the whole parity constraint and removes just the m words containing one 3-cycle and otherwise identities. In the original counts, these are words containing one 0 and otherwise 3s.

Let P be the joint law and P_0 the independent law. Put s_i=1 for even classes and −1 for transpositions, and c_i=Z_i−1. The ordered class-word likelihood ratio is
```
dP/dP_0 = 1 + product_i s_i + 2^(2−m) product_i c_i.
```
To derive this, condition independent uniform group elements on their conjugacy classes. The mean matrix of an irreducible evaluated on a uniform class representative is the scalar χ(class)/d by Schur's lemma. Expand the product-one indicator as the regular character divided by six, and use the three irreducible dimensions 1,1,2. This gives the ratio above after division by the unconditional closure probability 1/6.

If there is a transposition then c_i=0, so the ratio is either 2 or 0 according to the sign product. If all classes are even and exactly k are 3-cycles, the ratio is 2+(-1)^k·2^(2−k). It falls strictly below 1 only at k=1, when it is zero. The even-total-parity event alone gives a difference 1/2. Deleting the m exceptional words increases that difference by their P_0 mass, m(1/3)(1/6)^(m−1); no other change improves it since the corrected event is precisely where P>P_0.

Replay: enumerate all 6^m path-label tuples, form the m counts by position agreements between successive permutations, and histogram the words. For comparison the multiplicity of a word is the product of weights 2, 3, 1 at digits 0, 1, 3. The sums of absolute multiplicity differences for m=3,…,7 were 228, 1312, 7796, 46680, 279964; divide by twice 6^m. This shows the dependence remains larger than 1/2 even while the centered raw moment tends to zero.

### Optimal one-bit read: parity is exactly best

[Neményi's odd cyclic palettes](https://github.com/eliottcassidy2000/math/commit/9a54f87a1cbfc76d215283e5ccf35bd829bd21c1) distinguish the full named returns from the best local one-bit report. In the three-color S3 ring the best such report at every length m≥3 is just parity; its joint total variation distance is exactly 1/2. Consequently the full three-valued count gains precisely 2m/6^m over every one-bit bank.

Indeed, condition the likelihood formula on the bits. Each product term replaces its local factors by the conditional expectations of s or c. A nonconstant bit partitions the three classes by isolating one of them. With norm E|·| under the independent marginal, isolation of a transposition class (parity) gives norms (1,0); isolation of the identity gives (1/3,2/3); isolation of the 3-cycle class gives (2/3,2/3). A constant bit kills both products completely. If any site uses parity the c term vanishes, and the TV distance is at most 1/2. If no site does, the triangle inequality gives at most (2/3)^m(1+2^(2−m))/2 ≤ 2/9 for m≥3. Taking parity at all sites attains 1/2. Changing the meaning of an output bit leaves its norm unchanged; randomizing local binary maps cannot improve the maximum by convexity (condition on the chosen maps and average).

The proof separates two levels of the tournament/finite-group dictionary: the binary cycle stencil says that every pair misses the relation, whereas the common quotient says whether the whole loop can see it. This is a finite wheel result about shared labels, not a statement on consecutive primes or a proof of Gilbreath.
