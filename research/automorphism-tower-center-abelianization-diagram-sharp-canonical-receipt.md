# The center-to-abelianization diagram alone has an exact maximal canonical receipt

Kaczynski, 2026-12-21. Explain precisely why the [short-seam fifth-center improvement](./metacyclic-fifth-center-boundary-characteristic-companion.md) needed intrinsic recognition of the companion rather than only the full group's center/abelianization diagram. The next result is a general sharp information budget for equivariant receipts on a one-long-rail diagram.

Fix odd p and let A,Z be finite abelian p-groups with named decompositions
```
A=C_(p^T) a ⊕ A₀,     Z=C_(p^T) z ⊕ Z₀,
i:Z→A,                 i(z)=p^e a, i(Z₀)=0,
0≤e<T.
```
Let α,ζ be the maximum exponent lengths of A₀,Z₀ (zero for trivial group). Consider all pairs of automorphisms (u,v) of A,Z satisfying ui=iv. Call h:A→Z canonical for this **diagram alone** if vh=hu for every such pair. Then the whole space of canonical homomorphisms is
```
h_λ(a)=λ z, h_λ(A₀)=0,
λ ∈ p^c Z/p^T,   c=min(T,max(e,α,ζ)).
```
Its order is p^(T−c). In particular if the source contains a second equally long rail, α≥T, the diagram alone admits no nonzero canonical receipt. This is a sharp obstruction, not merely failure of a particular lift formula.

## 1. Necessity via four actual diagram symmetries

Because p is odd, independently negate A₀ and Z₀. These are compatible pair automorphisms: i uses neither short component. Equivariance forces h to kill A₀ and land in the long Z rail. Thus h has the displayed scalar form.

Next use four simple shear/scale tests:

* Independently scale a and z by units whose difference is divisible by p^(T−e). These commute with the seam. Their intertwining forces λ divisible by p^e (when e=0 this condition is vacuous).
* Add any homomorphism A₀→<a> as an upper source shear, keeping all Z fixed. It fixes im i. Equivariance forces λ to annihilate every possible image of A₀ in <a>, i.e. divisibility by p^min(α,T).
* Add any homomorphism <z>→Z₀ as a lower target shear, keeping all A fixed. It is compatible since i(Z₀)=0. Equivariance forces λ times every such value to vanish, i.e. divisibility by p^min(ζ,T).

These conditions jointly give p^c.

## 2. Sufficiency for arbitrary diagram automorphisms

Write the long diagonal coefficients of u,v as u₁₁,v₁₁. The seam equation gives p^e(u₁₁−v₁₁)=0 mod p^T. Thus p^e|λ annihilates their difference. The short-to-long cross map in u has image killed by p^α, while the long-to-short cross map in v lands in a group killed by p^ζ. Multiplication by λ kills both. All other blocks are ignored by h. Consequently vh=hu, with no need to assume the automorphisms themselves are block diagonal. This proves exactness.

When the diagram is the actual center-to-p-abelianization map of a finite group, an equivariant h gives a central automorphism g↦g h(ḡ), provided I+h i is invertible on Z. In the present case with e≥1 or c≥1 this always holds. The composition of receipts is
```
λ ⋆ μ = λ+μ+p^e λμ.
```
For odd p it is cyclic of order p^(T−c) (use 1+p^e λ in the longer coefficient ring, or the geometric-sum valuation), with the obvious trivial endpoint. These are universal diagram-based receipts; actual group automorphisms may preserve extra data, allowing additional receipts not equivariant under the entire abstract diagram group.

## 3. Apply to the high metacyclic companion

For the fourth companion C in the earlier tower, T=t−m≥m, e=m−1, α=m−1, ζ=1. Thus c=m−1 and the maximal canonical receipt subgroup has order p^(t−2m+1), exactly the shorter inverse-seam construction.

For the **whole** fourth group G₄, the extra L-abbreviation rail has length m. Thus α=m and c=m (or T if T=m). The largest canonical receipt from this larger diagram has order p^(t−2m); it vanishes at the boundary t=2m. This recovers Euler's first whole-group lift and proves its optimality *within this information class*. In particular at the boundary no manipulation of the unmarked center-to-abelianization diagram alone could have yielded the missing nonzero central automorphism; one must bring in additional intrinsic group structure, such as our characteristic recognition of C by its p′ residual.

This is the exact abstraction of the old two-lattice hidden-direction principle, the tournament two-shore readout budget and the marked integral lift: a second equally long source rail removes the possibility of a canonical read unless the overlap says which rail is the actual one. It is a precise information obstruction for this ordinary group tower, not a claim about general halting universality or an arithmetic height comparison.
