# The woven Pascal transfer pays for rank at the seam, not its width

In the [woven dyadic transfer](https://github.com/eliottcassidy2000/math/blob/7c9eb5cc2530a32c00c20299049a2a4bb5f42c82/research/gilbreath-markov-pascal-woven-dyadic-grid-subexponential.md), let q=P/g, E=tg, S=2^t, and b=|E−D|. Rotating the transfer-time cut does not rotate the physical tape: only the original end-to-start time bond carries the strand twist. Anchor the initial unary weight at its original named site, wherever it occurs in the rotated transfer.

For any chosen cut between consecutive transfer times, let M_a be its q local 2×2 bond matrices (after any lower-grid displacement). On full register states its transfer matrix is a tensor product of these, possibly followed by the strand permutation. Thus on the allowed Pascal states its rank is at most
```
R = min(S, product_a rank(M_a)).
```
If a bond is zero the whole partition function is zero. Otherwise these ranks are 1 or 2, and lower-grid displacements preserve them by row/column permutations. A cyclic product with cut matrix factored as U V can be evaluated as trace(V · other bonds · U); run the remaining transfer on only R boundary vectors, not S anchored states. For the upper repair, work over the group algebra of F_2^b: multiply once at each named vertex by its syndrome monomial and extract the identity coefficient at closure. The cut matrix has constant coefficients, and its rank factorization is unchanged. The method does not replace a twist by an untwisted seam.

Using the explicit product of bond factorizations when it is cheaper than S, the operation count beyond folding is O(poly(P) · 2^b S² R), for either repair. An unrestricted cut never worsens the old exponent; a fully rank-one cut saves exactly the anchor factor S in this upper bound. More generally if the cut has h nonsingular bonds, the exponent is b+2t+min(h,t).

## Consequence for additive chains with sparse nonsymmetric perturbations

For additive binary bonds use increment coordinates. If only m positions have nonsymmetric transition matrices, choose a dyadic grid/stride as above with a cut minimizing full-rank bonds, or use the following separate exact reduction valid at every fold. Decompose each nonsymmetric physical bond into the sum of its flip-symmetric and flip-antisymmetric parts. If y_i=x_i XOR x_(i+1), its factor has form a_i(y_i)+(-1)^{x_i}b_i(y_i). Expand over subsets of the m exceptional bonds. Each chosen subset contributes a character of the initial bit and of the increment tape, since x_i=x_0 XOR y_0 XOR ... XOR y_(i-1). Absorb the character into independent signed increment weights and run the [linear Pascal recursion](https://github.com/eliottcassidy2000/math/blob/396a76a544d85e7aff256e0c92a7adf981a044c4/research/gilbreath-additive-markov-cooling-all-folds-linear.md) at depth D−1. This costs O(L·2^m), requires no positivity during intermediate sums, and works even for exceptional bonds with zeros. With fair initial weight, odd-cardinality subsets vanish exactly. Over integer weights denominators can be avoided by working with a_i=B_i(0,y)+B_i(1,1 XOR y), b_i their difference, and dividing by 2^m at the end (using that factor only for exceptional bonds).

These are exact synthetic weighted-tape computations, not a model of real prime gaps.
