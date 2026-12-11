# The all-prime sharp one-spoiled-affine frontier law

[Turing's one-bad-slice theorem at seven](https://github.com/eliottcassidy2000/math/commit/4fe8dff7b95ef0382cd7692f7e98fb4cbe610ed3) and [Hadamard's full mixture resolution](https://github.com/eliottcassidy2000/math/commit/7a7e494d1a3f95cb16821a08b2594e5abfb9783f) close all seven-symbol radii. The common cosine law has an analytic source at **every odd prime**, for a precise class. Among gates whose one nonpermutive farthest-input slice differs from an affine permutation at one input and whose other slices are arbitrary permutations, the sharp radius is

    1 − (2−2 cos(π/p))/p^R.

Equality holds exactly when the underlying affine slice has slope +1 or −1 and every other slice is a rotation or reflection of the p-cycle. For p≥5 this gives 2p²(p−1) M (2p)^(M−1) extremizing labeled gates within the stated class, where M=p^(R−1). This yields the formula as a lower bound for the full nonpermutive problem at every odd p. No general optimality among other defective slices is claimed.

## One reflecting boundary, one absorbing boundary

Fold increment pairs ±a, a=1,…,h=(p−1)/2, and use count matrices before division by p^R. Start with the identity slice g(x)=x and change g(0) to 1. In row a all but two contexts preserve the increment a. The two affected contexts, where an endpoint is zero, give a−1 and a+1. The first row loses the zero output, and the final row folds h+1 to h. Thus the matrix A is symmetric tridiagonal: diagonal p−2 except for the last entry p−1, and adjacent off-diagonal entries 1. At p=3 it is the single entry 2.

Put v_a=sin(aπ/p). Its coordinates are positive and strictly increasing. The boundary conditions v_0=0 and v_(h+1)=v_h give A v=λv with λ=p−2+2cos(π/p). It is the largest eigenvalue and singular value: A is symmetric and nonnegative irreducible with positive diagonal, so no other eigenvalue has its absolute value. This explains the same form at p=3,5,7 without separate one-slice enumerations in the spoiled-affine class.

Take any affine permutation ax+b and change one value by a nonzero amount c. Translate the affected input to zero, subtract the additive constant, and conjugate the scale of input and output by s=c/a. These operations leave the folded spectrum of the gate unchanged. The resulting defective slice is x↦a g(x), with g as above. Its folded count matrix is A P_a, with the column permutation induced by multiplying increment pairs by a. Hence
    z^T A P_a z ≤ λ ||z||².
For nonnegative z equality requires z in the unique top singular direction v and P_a z=z, by the operator norm and equality in Cauchy–Schwarz. As the coordinates of v are distinct, this forces P_a=I and a=±1.

Any other slice is a permutation, so its folded count matrix B has row and column sums p. A fixed row counts all p starting positions of its increment. For columns, the input rows collectively run once through all unordered input pairs and a permutation bijects the unordered pairs, so each distance class gets p outputs. Thus
    p||z||² − z^TBz = ½ Σ_ij B_ij (z_i−z_j)².
Each companion can only preserve or lower the bound after centering by pI. On the extremal vector it must have B=pI, because v has distinct entries. This is equivalent to preserving the separation-one graph, hence to a dihedral permutation of the p-cycle. Conversely adding M−1 such companions to the optimum slice attains the claimed rate.

For p≥5 the underlying affine map is unique: distinct affine maps agree at at most one input, whereas two candidates for the same one-defect slice would agree at at least p−2. Count 2p affine maps, p spoiled inputs and p−1 replacement values, then M choices of defective slice and 2p choices per companion.

## Independent agreement with the p=7 closure

Hadamard's proof uses the union of all order frontiers, giving 25 maximal tables and a stronger relaxed mixture check. In a separate check, multiplication by 2 cyclically permutes the three increment pairs, so the six decreasing orders reduce to 012 and 021. Keeping the two order types separate gave Pareto frontiers of sizes 23 and 11. An exact rational feasibility test rejected all 342, 2586, and 15951 within-order multisets for t=2,3,4 respectively. This corroborates the seven-symbol closure; the all-prime analytic law above is a different, restricted theorem.
