# Planar Keller jets along a smooth divisor and a crossing

**Status:** PROVED for the stated boundary-extension problems over a characteristic-zero field. Research checkpoint, 2026-12-10. This is neither an exact polynomial construction nor a counterexample to JC(2).

**Inheritance.** [THM-3545, Catalan self-intersection Keller thickening](../../01-canon/theorems/THM-3545-catalan-self-intersection-keller-thickening-boundary.md) gives the nodal collision on a line to every finite transverse order. Here the line is replaced by an arbitrary smooth principal affine plane divisor, and an ordinary crossing has a separate compatibility gate.

## Smooth divisor: the only boundary condition is immersion

Let k have characteristic zero, A=k[x,y], R=A/(h) for a smooth nonempty divisor h=0, and δ=h_y∂_x−h_x∂_y acting on R. For P=(p,q) in R² the following are equivalent:

1. (δp,δq)=R.
2. P extends to a map in the h-adic completion of A with determinant identically 1.
3. For every N≥1 there is a polynomial pair F_N restricting to P and satisfying det DF_N≡1 mod h^N.

In fact, any polynomial pair F with that boundary and determinant 1 mod h^m extends to the next order without changing F mod h^(m+1).

**Proof.** Put T=(δp,δq). If F has determinant 1 on the divisor, its derivative over R sends the unimodular tangent column (h_y,−h_x) to T. The tangent is unimodular by smoothness, so T is unimodular. This gives necessity already at N=1. For sufficiency choose E∈R² with det(T,E)=1. Given det DF=1+h^m r (allow m=0 and start with any lift), correct by F↦F+h^(m+1)W. Modulo h^(m+1) the change in the determinant is
~~~
(m+1) h^m det(T,W mod h).
~~~
Indeed, at that order both derivative corrections are multiples of W; their mutual determinant is zero, including when m=0. Take W lifting −(r mod h)E/(m+1). The sequence converges in the h-adic completion, and differentiation is continuous there because it lowers order by at most one. This proves the claims.

**Hostile beyond a line.** On xy=1 prescribe P=(x²,x³−x), using R=k[x,x⁻¹]. Then T=x(2x,3x²−1) and E=x⁻¹(1,3x/2) gives determinant 1. The distinct points (1,1) and (−1,−1) collide in every polynomial approximation, and the determinant defect can be forced into every prescribed power of xy−1.

## Singular crossing: one more scalar is required

For h=xy prescribe A_0(x) and B_0(y) on the two axes, with common value c at the origin. Assume each polynomial boundary curve is immersed, i.e. its two derivative components generate the unit ideal over its coordinate ring. A formal determinant-1 extension exists **if and only if** det(A_0'(0),B_0'(0))=1.

Necessity follows by taking the two derivative columns at the origin. For sufficiency put F=A_0(x)+B_0(y)−c and J=det DF. In R=k[x,y]/(xy) the two components of (x∂_x−y∂_y)F generate exactly (x,y). On the punctured axes this follows from immersion; at the origin their linear terms form a basis of (x,y)/(x,y)² by the scalar condition, so Nakayama gives equality locally. Equality everywhere follows by localization. Therefore 1−J mod xy belongs to this ideal and equals det((x∂_x−y∂_y)F,W) for a polynomial lift W. Replace F by F+xyW, which preserves the boundary and has new J=1+xyr. The map
~~~
G=(x, y+∫₀ʸ x t r(x,t) dt)
~~~
has determinant J and fixes each axis pointwise. Its second coordinate is y times 1+xy times a polynomial in the sense G₂=y(1+xy U). Thus pullback by G is the identity on every graded layer of the xy-adic filtration, and has an inverse in the completion by successive lifting. The chain rule gives det D(F∘G⁻¹)=1. Polynomial approximations follow by truncating one order deeper than the desired determinant congruence.

## Lost information and next test

The map from a boundary prescription and a chosen starting jet to a corrected jet preserves the marked boundary morphism and its collisions; it does not preserve a bound on polynomial degree. The correction divides by the jet index and controls one coefficient at a time, not termination or behavior at infinity. The crossing scalar is a genuine reading from the overlap rather than an invariant of either branch alone. Next test: for a normal-crossing divisor with several components, determine whether all pairwise derivative constraints suffice for a single global formal correction, or whether there are extra obstructions in the chosen degree or support filtration.

For the ambient conjecture, see [Johnston and Prochno, Random planar trees and the Jacobian conjecture](https://arxiv.org/abs/2301.08221); no literature novelty is claimed for the jet mechanism.
