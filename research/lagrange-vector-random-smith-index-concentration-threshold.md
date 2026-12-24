# The vector logarithmic threshold is a random Smith-index threshold

Extend the [scalar conditional-ideal density](https://github.com/eliottcassidy2000/math/commit/1082dd82361bd9d2635a498720da788d899092e1) to a genuinely vector second output. Let x be Haar in Z_p, Y Haar in Z_p^k, Z a Haar k-by-m matrix, and W Haar in Z_p^m, mutually independent. Consider (x, xY+ZW) with m≥k. Given x=a and Z, the second output is uniform on the lattice p^A Z_p^k + Z Z_p^m, A=v_p(a). Let f(a,b) be the joint density, and let B=min_i v_p(b_i) be the content valuation of the target vector.

**Square coefficient matrix (m=k).** Uniformly at finite A,B,

    f(a,b) = (1−p^(−k)) min(A,B) + O_(p,k)(1).

Consequently the maximal pullback mass of any Haar target set of mass δ is

    [(1−p^(−k))/((k+1) log p)] δ log(1/δ) + O_(p,k)(δ).

**One or more extra columns (m≥k+1).** The exact essential supremum is

    (1−p^(−m))/(1−p^(−(m−k))).

In particular the threshold for bounded density in this family is exactly m=k+1 among m≥k. The k=1 formulas recover the earlier logarithmic law and bound 3/2 for two independent products at p=2.

## Index and the slow last pivot

The index of the lattice L=Z Z_p^m is p^S with S=B_1+…+B_k, independent geometric valuations with Pr(B_j≥h)=p^(-(m−j+1)h). To see this, take the minimum valuation in the first row and use an invertible column operation to make that row (p^B1,0,…,0). Given the first row, the lower rows stay jointly Haar under that invertible coordinate change. Projecting the quotient onto the first coordinate gives a quotient with index p^B1 and kernel the cokernel from the remaining columns in the lower rows. Repeat. This also embeds the last one-dimensional quotient in the original cokernel, so the largest Smith exponent is at least B_k. Full rank holds almost surely (the first k columns' determinant is a nonzero polynomial).

For m>k, the density is pointwise at most E p^S; evaluating the geometric factors telescopes to the stated finite constant. This is sharp: on the target region A,B≥j, every lattice with S≤j contains p^j Z_p^k, contributes p^S to the density, and is unchanged by adding p^A Z_p^k. These truncated expectations approach the upper bound.

## Averaging the named target over lattice orientation

For fixed Smith exponents e_1,…,e_k of L, its placement is uniform under GL(k,Z_p), by invariance of Z. The truncation by p^A replaces each exponent by e_i'=min(e_i,A). Let u=#{i:e_i'≤B}. For a fixed content-B target vector, the probability of lying in the random truncated lattice is the fraction of primitive vectors in the corresponding scaled coordinate box. Exactly,

    p^(−Σ_i(e_i'−B)_+) (1−p^(−u))/(1−p^(−k)).

To check it, divide a content-B Haar vector by p^B and condition it to be primitive. Coordinates with e_i'>B are forced to be divisible by p; at least one of the u unrestricted coordinates must therefore be a unit. The resulting density after multiplying by the index of the truncated lattice is at most p^(Σ_i min(e_i,A,B)).

Let M=min(A,B). For m=k the lower bound E[p^S;S≤M] follows from the same containment argument used above. The upper bound is E p^(B_1+…+B_(k−1)+min(B_k,M)): the excess over M lost in clipping Smith exponents is at least the excess lost from B_k, because the cokernel contains the last pivot's quotient. If U=Σ_{j<k} B_j, then E p^U=(1−p^(−k))/(1−p^(−1)), and E[(1+U)p^U] is finite. Conditional on U, the geometric last pivot gives E[p^B_k;B_k≤M−U]=(1−1/p)(M−U+1) for U≤M. Both bounds are therefore (1−p^(−k))M+O(1), with the same coefficient. Under target Haar Pr(M≥j)=p^(-(k+1)j); a layer-cake upper bound and taking subsets of content balls give the claimed sharp endpoint.

The joint orientation average is essential: a scalar Jacobian tail does not record whether a named target lies in the image lattice. The proof applies to independent Haar coefficient columns; it does not assume this randomness for multiple functions of one starting integer in the [Plasma composed-sample setup](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p02_two_starts/polynomial_samples.tex#L781-L826). See [the maximal-minor tail estimate](https://github.com/eliottcassidy2000/each-problem/commit/8503e629dbccc9aa7b6c670e652967122bbaca1d) for a different, far more general approach.

Archive comparisons: [marked affine Haar lifts](https://github.com/eliottcassidy2000/math/blob/e839205abb8c66209b7273725ffae78f151e08e7/05-knowledge/results/erdos_marked_haar_lift_geometric_mixture_20261212.md), [graded toric Jacobian image](https://github.com/eliottcassidy2000/math/commit/7652a0b409bd1039795c42d68725c1fdf77668d4), and [inverse-density saturation](https://github.com/eliottcassidy2000/math/commit/d0d00323d59924eaee777ae19e8ff5a1675805e5). The threshold here is caused by one geometric pivot whose rate exactly cancels its index weight, not by all pivots becoming critical together.
