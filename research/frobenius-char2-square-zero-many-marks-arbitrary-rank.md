# Ordered-mark descent for square-zero symplectic pencils of arbitrary rank

[Euler's many-mark theorem](https://github.com/eliottcassidy2000/absolute-shtuka/blob/d5ca6266502f3e5586880949303fe7512c70ff91/sources/frobenius-char2-square-zero-many-marks.md) assumes im N=ker N. The same problem at smaller rank has one extra intrinsic layer, and an exact simultaneous repair. Work over a perfect field K of characteristic two; this concerns one primary symplectic block, not cross-prime descent.

Choose V=U*⊕T⊕U with B the usual hyperbolic pairing on U*⊕U and symplectic form B_T on T. Write N(w,t,z)=(Sz,0,0), S symmetric nondegenerate. Then /ker N reports U, and ker N/im N reports T. Encode the named marks by W:E→U*, F:E→T, Z:E→U, and define two actual name subspaces
```
J=ker Z,           I=ker(F|_J),           H=S^(-1) W|_I .
```
The complete invariant is:
1. unmarked type (dim T and congruence type of S), J and I in the ordered name space;
2. the simultaneous O(S)-orbit of (Z,H) and the symplectic orbit of F|_J, with all domains named;
3. the original marked alternating Gram matrix G on E.

The symplectic orbit in (2) is just its relation space I and its Gram matrix (already G restricted to J); the orthogonal orbit has the scalar finite tests of Euler's maximal-rank theorem, including the canonical characteristic vector when needed. One must not retain W on all of J naively: it moves under the shear from T.

## Simultaneous repair

A centralizer element induces an isometry of S on U and a symplectic isometry of T. Once those actions are removed, it has the form
```
(w,t,z) ↦ (w+C t+L z, t+M z,z),
(C t)(z)=B_T(t,M z),          L+Lᵀ=M* B_T M.
```
This follows by comparing B on the three summands; it is also directly sufficient and fixes N. Hence the listed data are necessary.

After applying the two isometries, suppose Z,H and F|_J match. Write Δ for differences of marked arrays. First prescribe M on im Z by M Z=ΔF, well-defined since ΔF vanishes on J. Because ΔW is zero on I, the additional prescription
```
B_T(F(j),M z) = ΔW(j)(z)     for j∈J, z∈U
```
is well-defined on im(F|_J). For z=Z(e) it is exactly equality of G(j,e), so the existing M obeys it. Extend M on a complementary basis of U: nondegeneracy of B_T represents each required linear functional on im(F|_J). Now ΔW−C F vanishes on J; it defines L_0 on im Z by L_0 Z=ΔW−C F. The remaining G equalities say that the symmetric part L_0+L_0ᵀ on im Z equals M* B_T M. First choose an arbitrary L_* on U with this prescribed alternating symmetrization, using triangular matrix entries. Then L_0−L_* is symmetric on im Z and extends to a symmetric map on U by the cross-block transpose rule. Thus both shears lift *every named mark at once*.

## Constructing the finite-field model

If the listed invariants match around a Frobenius orbit, work over the finite field of an eigenvalue. Descend the name relations and Gram arrays, and construct Z,H using Euler's orthogonal/symplectic marked-span construction. Likewise construct F|_J in T from its relation space I and descended alternating Gram, then extend F linearly to E by any complement of J. The cross terms of G prescribe the evaluation of W(j) on im Z by
```
W(j)(Z(e)) = G(j,e) − B_T(F(j),F(e)),   j∈J .
```
This is well-defined because the restriction on J already matches. On I it agrees with W=SH by the named Z,H pairing. Extend W|_J linearly while retaining W|_I=SH. On a complementary basis of E, the remaining alternating G entries for pairs of quotient marks are arbitrary cross evaluations of W on their independent Z-values, so a triangular choice solves them over the same finite field. This constructs all marks, not merely the unmarked form. Restrict scalars with the trace pairing around each orbit. No source global axiom or assertion about absolute shtukas beyond this local model follows.

The maximal-rank result is the special case T=0, I=J. At the opposite extreme N=0, Z=H=0 and the result reduces to the usual relation-and-Gram classification of ordered symplectic marks. These checks do not erase the intermediate T layer.
