# All k-dimensional binary cuffs: exact joint defect and minimum test bank

Extend [Gauss's binary quotient pants](https://github.com/eliottcassidy2000/math/blob/e24f63f1ff377a1e1e0830d93b8fef1f71b90ea9/05-knowledge/results/gauss_binary_pants_smith_after_switching_20261211.md). In a flip-code quotient Q=F_2^d, let M_U be the integral normalized Walsh condition on every U-coset. For 1<=k<=d, write I_k for the intersection of M_U over all k-dimensional U. Then in the Newton basis of **any** single linear frame,

    I_k = direct sum_(S subset [d]) 2^min(k,|S|) Z x_S.

Consequently I_k/M_Q has invariant factor 2^(j-k) with multiplicity binomial(d,j) for every j>k. In particular there are at most k levels of visibility even if all k-cuffs are used. The smallest bank of k-dimensional cuffs attaining I_k has exactly binomial(d,k) members. Every frame gives an optimal coordinate bank.

## Proof of the exact lattice

In the chosen frame a coordinate k-plane requires divisibility by 2^|S intersection U| at coefficient S. Maximizing over all coordinate k-planes gives 2^min(k,|S|), so the coordinate bank suffices if this candidate lattice N_k is stable under change of frame.

An XOR of coordinate variables has integral squarefree coefficient at degree t divisible by 2^(t-1) for t>=1, by expansion of (1-product(1-2x_i))/2. The same divisibility holds for an affine coordinate with an added constant. After substituting affine coordinates into a monomial of degree m, the degree-t coefficients are divisible by 2^max(t-m,0): in a product term, degree after combining repeated variables is at most the sum of the original degrees, and there were at most m nonconstant factors. Multiplying by 2^min(k,m) gives divisibility by 2^min(k,t), for all t. Thus N_k is preserved by any affine frame change and its inverse. Use a frame adapted to an arbitrary U to see N_k subset M_U. This proves the equality and the Smith law in one common integral frame.

## Sharp test count

Necessity is not a counting argument on functions. Work on the subfamily 2^(k-1) times a squarefree homogeneous degree-k polynomial with coefficients 0 or 1. In a U-adapted frame, all seam slots involving fewer than k U-variables pass automatically. Modulo 2, the substituted polynomial still has total Boolean degree at most k. Therefore the only potentially failing slot uses exactly the k U-variables, with no extra outside variable. Its coefficient is the pairing of the degree-k coefficient vector with the Plücker vector of U: for each monomial the contribution is the determinant of the restricted k-by-k matrix over F_2 (permanent is the same in characteristic two).

Each cuff imposes at most one linear condition on the binomial(d,k) dimensional coefficient family. Fewer cuffs cannot force all coefficients to vanish mod 2. A witness vector in their common kernel passes the bank but lies outside I_k in the original frame. The complete coordinate bank gives equality. This lower bound is valid after an arbitrary flip-code quotient; only the surviving dimension d matters.

For d=6, even all 2-dimensional cuffs leave 20 independent factors of order 2, 15 of order 4, 6 of order 8, and 1 of order 16. Exactly 15 two-cuffs suffice to see everything that any two-cuff can see. This is a fixed-frame divisibility theorem, not an archimedean height estimate.

## Which banks attain the bound? Exactly those spanning the Plücker space

In fact a bank attains I_k if and only if its Plücker vectors span wedge^k Q over F_2. Necessity is the degree-k witness above. For sufficiency, contractions of those vectors by covectors span wedge^r Q for every r<=k, and those contractions are linear combinations of wedges of r directions inside individual bank members. Thus the r-dimensional subcuffs of the bank span wedge^r Q. A U-test implies the W-test for W subset U by working in an adapted frame.

Proceed by induction in r. If f in the bank intersection already belongs to N_(r-1), subtract its terms of degree <r in one Newton chart; those terms are in N_r, leaving 2^(r-1)g with g integer-valued. In a W-adapted chart for an r-subcuff, the W-test for this remainder says all coefficients of g using every W-variable are even. Equivalently the r-fold Boolean difference along a basis of W vanishes mod 2, at every point. If the mod-two Boolean degree of g is D>=r, its degree-(D-r) symbol after these differences is the contraction of its nonzero degree-D symbol by the wedge of the r directions. This follows by expanding the translated Boolean monomial: the degree-minus-one part of one difference is contraction by the translation vector, and repeated-variable reductions contribute only to lower degree. Since the available wedges span, some contraction is nonzero (contract any r of the indices of a nonzero top coefficient). This contradicts the W-tests. Hence g has mod-two degree <r; in the chosen chart all its remaining coefficients have degree at least r, so they are even. Thus f belongs to N_r. Starting at N_0=Z^Q proves the claim.

A minimum bank need not be a coordinate atlas: any decomposable basis of the Plücker space suffices. Higher Newton orders are recovered by tests on *all cosets* of the chosen cuffs; testing only basepoint cuffs would not justify this conclusion.
