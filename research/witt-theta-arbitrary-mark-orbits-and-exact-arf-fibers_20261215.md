# Theta-refinement fibers for arbitrary marks and their Galois orbits

Extend the [isotropic theta fiber count](https://github.com/eliottcassidy2000/absolute-shtuka/blob/788c28dc3803152f7e2c78ab9a3a01839e24777a/sources/witt-theta-refinement-fiber-count-with-marks.md) to *nonisotropic* marks and to marks not initially defined over the fixed field. This prices refinements of a fixed residue clock, not the [higher-digit repair count for preserving an integral quadratic form](https://github.com/eliottcassidy2000/absolute-shtuka/blob/a9476ea67c42a3a7a983d49110802a2eed420f8f/sources/witt-clock-integral-quadratic-mark-exact-digit-cost.md).

Work over a fixed even finite field \(\mathbf F_q\) in a \(2g\)-dimensional symplectic space \(V\); any exact semilinear symplectic residue clock has this description by finite-field descent. Let \(W\le V\) be any marked subspace, \(\operatorname{rank}(B|_W)=2s\) and \(\dim\operatorname{rad}(B|_W)=r\). Prescribe a quadratic form \(P\) on \(W\) whose polar form is \(B|_W\). The exact number of refinements of \(B\) restricting to \(P\) is \(q^{2g-2s-r}\).

* If \(P\) is nonzero on the radical, **split and nonsplit fibers have equal size**.
* If \(P\) vanishes there, it induces a nondegenerate quadratic form on the \(2s\)-dimensional quotient \(W/\operatorname{rad}(B|_W)\). Let \(\epsilon=+1\) if that form is split and \(-1\) otherwise. Then the signed excess of split over nonsplit invariant refinements is exactly
\[
 \epsilon\,q^{g-s}.
\]
Thus each count is half the total plus or minus half this excess. This handles a marked anisotropic plane as well as an isotropic mark with nonzero value. Over an even-degree coefficient extension all these signs look split upstairs, so the lost distinction is genuinely at descent.

## Why the radical and its quotient are the needed marks

Choose a nondegenerate symplectic complement \(S\) to the radical \(D\) inside \(W\). Split \(V=S\perp H\perp Z\), with \(H\) a \(2r\)-dimensional symplectic space in which \(D\) is Lagrangian, and \(Z\) of dimension \(2(g-s-r)\). This splitting follows by pairing a basis of \(D\) with dual partners and completing the rest. Every quadratic refinement splits as the sum of its restrictions to these orthogonal factors. The restriction on \(S\) is prescribed. A refinement on \(H\) has its first \(r\) square coefficients prescribed and its conjugate \(r\) coefficients free. If even one prescribed coefficient is nonzero, additive character orthogonality gives signed sum zero on \(H\). If all are zero, all \(q^r\) possibilities on \(H\) are split. Free refinements on \(Z\) have signed sum \(q^{g-s-r}\) by the quadratic Gauss-sum pair calculation in the isotropic note. Multiply the signs and signed sums to obtain the formula. For example a *nonsplit* two-dimensional mark in rank four over \(\mathbf F_2\) gives one split extension and three nonsplit extensions, reversing the split two-plane's three versus one.

## Marks initially given upstairs: the exact compatibility test

In the descended frame write the upstairs field \(E=\mathbf F_{q^h}\) and the coefficient action \(\Gamma=\operatorname{Gal}(E/\mathbf F_q)\). Fix one invariant reference refinement \(Q_0\). Arbitrary marked values \(P_i\in E\) on vectors \(v_i\in V_E\) need not define a form or be invariant by themselves. Assign to each conjugate \(w_{i,\gamma}=\gamma(v_i)\) the scalar
\[
 b_{i,\gamma}=\gamma\bigl(\sqrt{P_i-Q_0(v_i)}\bigr).
\]
The square root exists uniquely in \(E\). There is an invariant refinement with all the prescribed marks **if and only if** every \(E\)-linear relation among the conjugate vectors is satisfied by these scalars with the same coefficients. Indeed any other refinement is \(Q_0+\ell^2\) for an \(E\)-linear functional \(\ell\), and invariance is equivariance of \(\ell\). The condition gives a well-defined equivariant functional on the \(\Gamma\)-stable span of the conjugates. Descend that span to \(\mathbf F_q\), extend its descended functional linearly to the whole fixed frame, and extend scalars back. The marked restriction to use in the fiber formula is exactly \(Q_0+\ell^2\) on the descended span. Thus the counts above apply even when the initial vectors were not fixed. No norm of an arbitrary upstairs value can replace this relation test.

Checking conjugates or marks pair by pair is not sufficient in general. In a base isotropic plane take named marks \(v,w,v+w\) with required values \(0,0,1\), respectively, in a frame with \(Q_0(v)=Q_0(w)=0\). Every pair of prescriptions extends, but all three violate the single three-term relation. This is a finite marked-theta obstruction, not a new compatibility hypothesis supplied by the Witt-frame Lean caller.
