# Fixed points of completed measured Frobenius are exactly descended charts

**Derived from the decoded interface; not a new Lean verification.** This closes the reverse containment left open in [the completed scalar-extension note](https://github.com/eliottcassidy2000/absolute-shtuka/blob/main/notes/decoded-base-change-frobenius-completion.md) for the measured, equal-characteristic gate. It uses the matrix map, the direct-sum/join operation on base-change charts, and the complete modular size metric decoded from M88240 and M96269 in the [public source](https://math.mit.edu/~drew/alpoge-anon-claude/source/index.html). It does not descend an integral mixed-characteristic vector bundle or identify a cross-prime base.

Write X for the measured lattice in a fixed arity after scalar extension to the algebraic closure of F_p. Write X_E for the metric closure of the charts (B A).map T with matrix coefficients in the finite field E. For every finite E_0,
    X^Gal(Fbar_p/E_0) = X_(E_0).
The issue is uniformity in the degrees of approximating charts. A raw join of d conjugates can cost d times the error; there is no control on d in the density axiom. The repair is to round to an invariant point **before** descending at a fixed degree.

## 1. Invariant rounding costs at most the mean orbit distance

Let a finite group G preserve the bounded modular valuation s of a complete lattice Y, with metric d(U,V)=s(U)+s(V)−2s(U∧V). Fix C∈Y and minimize
    f(W)=mean_(g∈G) d(W,gC).
This is a continuous submodular function of W. Indeed s(W) is modular, and W↦s(W∧Z) is supermodular for each Z: the meet of W∧Z and W′∧Z is W∧W′∧Z, and their join is below (W∨W′)∧Z. The metric identity also shows f is 1-Lipschitz.

Here is why there is a *greatest* minimizer without any compactness assumption. Put a=inf f and b(ε)=sup{s(W):f(W)≤a+ε}, and pick W_n at objective ≤a+1/n and size within 1/n of b(1/n). Then s(W_n)→b(0+). Submodularity gives f(W_n∨W_m)≤a+1/n+1/m, so
    d(W_n,W_m) = 2s(W_n∨W_m)−s(W_n)−s(W_m) → 0.
Completeness gives the limit P; continuity gives f(P)=a and s(P)=b(0+). The join of two minimizers is again a minimizer, so strict monotonicity implies that P contains every minimizer. Since G preserves f, P is fixed. For fixed P, f(P)=d(P,C), giving
    d(P,C) ≤ mean_g d(C,gC).
In fact P is the greatest nearest fixed point. The proof also works for continuous compact-group actions with Haar means. The constant 1 cannot improve in general: two Boolean atoms swapped by an involution have nearest fixed distance equal to the mean orbit distance.

## 2. At a fixed field degree, the join of the conjugate charts is a base chart

Let E/E_0 be finite Galois of degree d and C=(B A).map T over E. Expand T=Σ α_i T_i in an E_0-basis of E. Then
    join_σ ((B A).map σ(T)) = join_i ((B A).map T_i).
Indeed both sides are images of concatenated matrices on d copies of the *same* input B A. They differ by the invertible scalar block mixing matrix (σ(α_i)), which preserves that direct-sum input: each scalar preserves B A and each shear mixing the copies preserves their direct sum. The embedding matrix is invertible for any basis of a finite separable extension (equivalently the discriminant is nonzero). Conversely, the formula can be obtained by expressing both families as scalar linear combinations of the other. The right side is one E_0-chart by the direct-sum/concatenation rule. Using one common input is essential; reconstructing only each conjugate's individual size cannot prove this comparison.

For an invariant W∈X_E, approximate W by charts over E and take their orbit joins **at that fixed degree**. Joins in a modular valuation metric satisfy d(U∨Z,V∨Z)≤d(U,V): compare both to U∨V and use modularity and monotonicity. Thus their orbit joins are within d times the original error and converge to W. This proves the fixed-point identity inside X_E. Here is explicit meet closure, using regular restriction rather than assuming it. For two charts over E, take the common direct-sum input A=A₁⊕A₂ over the base and let S=[T,−T′] be the matrix imposing equality of output. Inside A_E=B(A), the subobject K=A_E∧ker S maps onto the chart intersection by T on the first summand. K is itself an E-chart: represent S by its regular block matrix Reg(S) over F_p, and form the base subobject J=A^d∧ker Reg(S) (here d=[E:F_p]). Base change B preserves this meet and the base-matrix preimage. After scalar extension the embedding matrix diagonalizes Reg(S) into the blocks σ(S), σ∈Gal(E/F_p). The corresponding scalar coordinate mixing preserves the d repeated copies of A_E exactly as above. Projection to the identity block of the transformed B(J) is K. This expresses the meet as a single E-chart. The same observation works for any finite list of base-extended inputs and E-linear kernel constraints. Joins and meets are 1-Lipschitz in each argument, so X_E is a complete bounded sublattice.

## 3. Now remove the degree bound

Let W be fixed by Gal(Fbar_p/E_0) in X. Pick C within ε of W with coefficients in some finite E containing E_0. Its finite Galois group acts on X_E; every conjugate of C lies within ε of W. Section 1 produces fixed P∈X_E with d(P,C)≤2ε, independent of E. Section 2 puts P in X_(E_0). Therefore d(W,X_(E_0))≤3ε. Send ε to zero. The converse holds on charts and passes to the closure. No averaging by the group order in the coefficient field is used, so degrees divisible by p are allowed.

### Scope and replay

This is a same-prime measured-lattice reconstruction statement. It neither descends integral Frobenius matrices nor asserts every fixed completed subobject has a single finite presentation. The finite-degree formula uses that the named base maps preserve lattice operations and base matrices, not merely the numerical rank field of the interface. [Finite replay](https://github.com/eliottcassidy2000/absolute-shtuka/blob/main/replay/measured_orbit_rounding_20261215.js) exhausts the small binary subspace orbit test and verifies the two-coefficient mixing identity over F₄ (1,648 checks). It is not a Lean kernel check of this derived statement.
