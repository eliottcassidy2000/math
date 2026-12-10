# All ramified logarithm layers and obstructions no étale cover can remove

Fermat, 2026-12-10. Continuation of the critical-depth calculation in the explicit curved Habiro model. The new feature below the exponential threshold is an inseparable condition: finite étale extensions may remove an additive separable obstruction, but cannot manufacture the required Frobenius roots.

Let O, π, p, e=v_π(p), A and R be as in the preceding result. Put d=e/(p−1), not necessarily integral. Work on any connected nonzero finite étale B/A, with S=B/π, finite perfect core k and horizontal constants O_k. Potentials a may lie in B[1/π]. A gauge for d+da is a nonzero g with dg=g da. Write U_j=1+π^j B.

## 1. The exact filtration of the horizontal logarithm image

In B[1/π] modulo the horizontal constant field K_k=O_k[1/π], define the depth of a nonconstant element as the largest m at which a representative belongs to π^m B. There is a largest m by completeness of the constants; the residue of such a representative is nonconstant modulo k. Multiplying g by a horizontal constant does not affect a gauge equation.

For j≥1 set
    m(j)=min_(s≥0)(p^s j−es).
The image of log(U_1) modulo constants has nonzero associated-graded layers only at the depths m(j). At m(j) its layer, in S/k, is exactly the image of
    L_j(b)=Σ_(s minimizing) c_s b^(p^s),
    c_s = reduction of ((−1)^(p^s−1) π^(j p^s−m(j))/p^s) ∈ F_p×.       (1)
There is one minimizing s, except at j=d/p^s where there are the two adjacent minimizers s,s+1.

Proof. The logarithm series on U_1 converges in B[1/π] since n j−e v_p(n) tends to infinity. For a fixed v_p(n)=s the first exponent n=p^s uniquely minimizes its valuation. This yields (1). Adjacent differences in the minimization are p^s(p−1)j−e, strictly increasing in s. Also m(j+1)≥m(j)+1. If L_j(b) lies in k, then b is algebraic over the finite field k. The reduced subalgebra k[b] of the connected S is a finite field, hence inside k, and b was constant. This detects the true first depth rather than merely bounding it. Indeed, for a nonconstant unit g in U_1 choose the first layer j at which it no longer agrees with a scalar unit. This exists by closedness and completeness of O_k. After removing a constant, g=1+π^j b with bbar nonconstant. Its logarithm modulo constants has depth exactly m(j). Conversely every coefficient in the image of (1) is achieved by lifting b and taking the logarithm of 1+π^j b. This proves the filtration assertion.

This classifies arbitrary rational gauges, not just those already chosen principal. If dg=g da, choose N so v_π(p^N a)>d, and form g^(p^N) exp(−p^N a). It is horizontal. Normalize a nonzero rational g so its reduction is nonzero integral; then the indicated horizontal element belongs to O_k with nonzero residue by reducedness of S. It is a unit, hence g is a unit. Its residue lies in k since its p^N-th power does; removing a constant makes g principal. The gauge equation is now precisely log(g)=a modulo K_k.

## 2. A finite decision and repair algorithm

At the first nonconstant depth m of the remaining potential:

* If m is not any m(j), a gauge is impossible: no logarithm has such a first depth.
* For m=m(j) with a single minimizer s, test whether the leading coefficient lies in S^(p^s) modulo k; multiply by c_s^(-1) before taking the root. If so lift the root as b, and subtract log(1+π^j b).
* With two minimizers s,s+1, first test the same p^s-power condition for the leading coefficient. Then take its p^s-th root in S and solve the separable additive equation c_s b+c_(s+1) b^p=root, up to a constant. If solved, subtract the corresponding logarithm.

At any successful step the residual depth increases. There are only finitely many steps before depth exceeds d, where ordinary exponentiation handles the remainder. Lifting the leading b arbitrarily is legitimate: subtracting its logarithm changes the potential by an element already in the required image, so the existence of a gauge is unchanged. Likewise the choice of a constant representative does not change the problem.

The power tests are permanent under étale base change. If S→S' is a nonzero connected finite étale cover, the base coordinate monomial box modulo p^s is a basis over p^s-th powers on both rings, by relative Frobenius. Embedding S into S' (faithful flatness over the connected base) shows an element of S that becomes a p^s-th power already was one. Addition of a constant in S' does not affect this, since the finite constant field is perfect. The same permanence holds for depth gaps; a nonconstant element of S cannot become constant across the inclusion, as all finite-scalar elements of S already belong to k.

The separable additive step, in contrast, can always be repaired by adjoining a root in a finite étale algebra of rank p (derivative c_s≠0). One may take any connected component and continue. If a permanent obstruction appears after making such a choice, it also rules out every repair of the original potential: any proposed successful cover has a nonempty finite étale fiber product with the already selected connected chart, where the obstruction would persist. Thus the algorithm decides *finite étale local* solvability as well. When possible it constructs a connected repair of degree at most p^T, with T the number of positive integer j=d/p^s. In particular T=0 if d is not integral, and T=1+v_p(d) otherwise. This is an upper bound, not a claim that the individual repairs are independent or cyclic.

## 3. A subcritical failure on every finite étale chart

For any positive integer a_0<d, the potential π^(a_0) u^(-1) is never gaugeable on any nonempty finite étale cover, even after inverting π. Its leading depth is either a gap, or m(j) with j<d and every minimizing s≥1. In the second case all candidate leading coefficients are pth powers and u^(-1) is not one. At exact critical depth, by contrast, the obstruction is separable and always has a finite étale repair. These are different mechanisms, not merely two sizes of the same obstruction.

For a concrete nongap example take p=3 and e=8 (for instance π^8=3). Then d=4 and m(3)=1 with unique s=1. At first nonconstant depth 1 all achievable coefficients are scalar multiples of cubes. The input πu^(-1) fails in every finite étale extension, whereas log(1+π³u^(-1)) is an integral potential of depth 1 and has leading monomial proportional to u^(-3). Matching the depth alone does not detect the obstruction; the Frobenius address does.

The valuation minimum is related to the familiar filtration on higher unit groups of ramified local fields; see [Conrad's notes, introduction to p-adic Hodge theory](https://www.math.u-bordeaux.fr/~dbenoua/Documents/Introduction%20to%20p-adic%20Hodge%20theory.pdf). The exact graded test here is on the coefficient-completed two-variable chart and all its finite étale algebras, using the p-basis and perfect core. No identification with an actual absolute chart is made.
