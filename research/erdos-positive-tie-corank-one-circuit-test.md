# Corank-one exposures and a principal-minor test for optimal positive ties

[Shannon's optimal-circuit reduction](https://github.com/eliottcassidy2000/math/blob/da521f6e94b4e69e42dd62b9025615dc8bf86497/research/shannon-space-reason-optimal-positive-tie-circuit-and-exposure.md) puts r+1 positive comparisons on a common projected line. Here is an exact algebraic filter: the signed-lift tests are ordinary and bordered principal minors of one r×r matrix. Moreover, if they pass, a semidefinite exposing matrix of corank one already certifies the full rank ceiling. A singular exposure is not automatically an obstruction.

## Circuit coordinates

Write each tie as z_i^T H h_i=0, where z_i is in the desired affine kernel K and h_i has nonzero projection to the common line. Number the vectors 0 through r. Scale z_i by its nonzero circuit coefficient; now sum_i z_i=0. Use z_1,...,z_r as basis of K, so z_i=e_i for i>0 and z_0=−1 in these coordinates. Divide h_i by its projected scale and take h=h_0 after this normalization. Then h_i=h+b_i with b_i in K and b_0=0. Let B have columns b_1,...,b_r.

The signed-lift condition says every family choosing one of z_i,h_i per index spans a subspace containing K. For a nonempty set S of indices choosing h_i, subtract one selected h-vector from the others. The remaining r kernel columns must be independent.

* If 0 belongs to S, anchor at h_0. Set I=S minus {0}. Modulo the unchosen z_j=e_j, the only matrix is the principal B[I,I]. Its determinant must be nonzero, with the empty determinant understood as one.
* If 0 does not belong to S, set I=S and anchor at any h_j in I. Modulo e_j for j not in I, the columns are the differences of the b-columns restricted to I and the all-ones column from z_0. These are independent exactly when the bordered principal determinant det([[B[I,I],1],[1^T,0]]) is nonzero. To see this, a relation among the differences corresponds to a vector of coefficients with sum zero, and the all-ones column supplies the final unknown.

The all-z choice is automatic. This proves necessity and sufficiency of the stated minors for the signed-lift condition, not for general PSD feasibility.

## The extra rank test is automatic at corank one

Write A for H restricted to K and x for the column of H pairing its basis vectors with h. In the coordinates above, the r nonzero-index equations fix x_i=−(A b_i)_i, and the zeroth equation is sum_i x_i=0. Thus the exposing matrix is exactly sym(B). If it is positive or negative semidefinite, every PSD A satisfying trace(A sym(B))=0 is supported on its radical.

Suppose the signed-lift conditions pass. Any viable rank-one A would require x in im A. Write A=uu^T, x=t u. Choose H(h,h)=t² and put the other complementary coordinates to zero to obtain a full rank-one PSD lift on the coefficient space. Represent it by a scalar functional ℓ, so every comparison has equal absolute scalar lengths. For each tie choose a signed difference of its original displacements annihilated by ℓ. These are exactly the z_i/h_i choices up to rescaling. By the signed-lift condition they span K, forcing ℓ to vanish on K, contradicting A≠0. (If a witness must satisfy additional strict comparisons, adding a small multiple of this lift to the given chart preserves all strict margins.)

Consequently a passing signed-lift test and a semidefinite exposure with radical of dimension at most one suffice. For radical dimension two, any failure that survives the signed-lift tests must have A rank exactly two, hence im A equals the radical; testing range compatibility becomes a linear condition on a symmetric 2×2 form required to be positive definite. Thus no rank-one search is needed in that case either.

This is a filter for the open degree-57 depth-six question, not a new construction at the 1,730 tie target. Weights and circuit coordinate matrices are algebraic proof data; they do not consume dyadic address depth.
