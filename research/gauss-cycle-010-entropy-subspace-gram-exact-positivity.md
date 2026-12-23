# Exact Gram positivity on the subspace lattice

Cycle 25/223, 000010 (threshold protocol method excluded, read opening summary only). Standalone entropy/absolute-shtuka toy model: do not confuse this mutual-information kernel with any specific Gaussian covariance asserted by a source.

Fix q a prime power and n-dimensional V/F_q. Let X uniform on V* and let U<=V specify all linear observations from U. Then I(U;W)/log q=dim(U intersect W). Consider a kernel K_f(U,W)=f(dim(U intersect W)) for all subspaces.

## Complete Gram test and repair
Write f(d)=sum_{r=0}^d [d choose r]_q a_r (unique triangular q-binomial transform). Then K_f is PSD if and only if every a_r>=0, r<=n. More generally its exact inertia is the numbers of subspaces of each dimension whose a_r has the corresponding sign. Proof: let Z(U,A)=1[A<=U] be the incidence matrix in an inclusion-compatible order; it is unit triangular. K_f=Z diag(a_dim A) Z^T, because summing over A<=U intersect W gives the q-binomial expansion. Sylvester inertia law proves both directions. In particular this computes the determinant on all nonzero subspaces when a_0=0, by the same factorization with the zero subspace deleted.

For f(d)=alpha^d-1 (alpha>1) the coefficients a_r=product_{i=0}^{r-1}(alpha-q^i), r>=1, and a_0=0. To see the identity first alpha=q^j: counting all linear maps F_q^j -> F_q^d according to their image gives [d choose r]_q times the product counting surjections onto an r-space; remove the zero map. Since polynomial identity at infinitely many alpha, it holds for all real alpha. Thus positivity in dimension n holds exactly for alpha>=q^(n-1), or discrete alpha=q^j with 1<=j<n-1. Across ALL dimensions it holds exactly at alpha=q^j, j=1,2,... . At alpha=q, this is the centered common-character kernel: one feature for every nonzero vector in U, overlap count q^dim(U intersect W)-1. Its linear dimension is at most the number of projective lines, because proportional vectors have identical incidence profiles. Independent direct sums multiply K+1, so entropy itself is recoverable by the log, not by treating its logarithm as a Gram pairing.

Differentiate at alpha=1: f(d)=d has a_r=product_{i=1}^{r-1}(1-q^i). Hence exact entropy Gram inertia has positive contributions from every odd-dimensional subspace, negative from every positive even dimension, and only the zero-subspace null row. Raw mutual information is not a universally positive Gram pairing, even for linear rank entropy.

## Arbitrarily high-order strict principal test failure
Choose m>=3 distinct lines in F_q² (q+1>=m), take t>=2 independent copies so U_i=L_i tensor F_q^t (dimension t, pairwise zero intersection). Choose W of dimension mt-1 containing their common ambient 2t-space, possible since (m-2)t>=1. The Gram of normalized mutual information on U_1,...,U_m,W is [[t I_m,t 1],[t 1^T, mt-1]]. Every proper principal submatrix is positive definite: if W present with k<=m-1 lines its Schur complement is mt-1-kt>=t-1>0. The full Schur complement is -1, so determinant -t^m. Thus no finite-order hierarchy of proper principal tests certifies this entropy kernel in arbitrary dimensions.

This supplies an exact corrected positivity family, rather than abandoning the entropy source. It does not construct an absolute shtuka, prove RH, or assert that a specific proposed Gaussian filtration uses this raw mutual information.

## Archive joins
- [Physical tournament cyclic Gram kernels](https://github.com/eliottcassidy2000/math/commit/8abebf1eb3d084f58d7c44341242e88da02169f7): a positive pairing needs named feature coordinates and an actual congruence, not separate pair checks.
- [A000568 divisor Möbius convolution](https://github.com/eliottcassidy2000/math/commit/57da8845f0fc3964f40d59c893602b57a5966a4a): triangular incidence transform exposes which coefficients carry the sign.
- [Dyadic Rule90 debt entropy](https://github.com/eliottcassidy2000/math/commit/2b727472304592c0ad0ae23618cce3daf40e1f26): entropy is a valuable scalar budget but its exponentiated feature counts may be what glue.
- Peer low-Hamming order register: exact local separability is weaker than global recoverability; here even every proper principal register can pass strictly and still the full Gram fails.
