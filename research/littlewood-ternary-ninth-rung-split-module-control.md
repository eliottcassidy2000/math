# Splitting the last module would delay completeness by one rung

The [actual ternary tower](https://github.com/eliottcassidy2000/math/commit/eb981b9141970fc53cbf8843e60b940dee578971) stops at rung nine. Its final new factor uses a nonsplit module L=Z¹(T,U) of dimension four, with T=GL₃(2) and U the natural three-space. There is a same-size control: replace L by U⊕1 at rung nine, keeping the other side and both groups. **The split control is centerless, but its first automorphism step has outer quotient C₂. It becomes complete after exactly that one extra step.** The arithmetic is conditional on this replacement; it is not a tenth rung of the actual tournament tower.

Write T₁,T₂ for the two factors and Uᵢ for their natural modules. The split 12-dimensional register is
```
M = (U₁ ⊗ U₂) ⊕ U₂
```
with the latter summand trivial under T₁. It has the same dimension and composition factors as the actual L₁⊗U₂. Put J=M⋊(T₁×T₂). Its module is the characteristic O₂(J) and there are no invariants under both factors. The two quotient factors cannot swap: the fixed space on the first side has dimension three and on the second has dimension zero. Neither can apply inverse transpose, since the natural and dual modules are inequivalent. The linear commutant has only the identity as an invertible element: each summand has scalar endomorphisms, and a map between the summands would give first-side invariants or coinvariants of the natural module. Thus the only possible outer action comes from cohomology.

## The exact extra bit

For the crossed summand U₁⊗U₂, H¹(T₁×T₂,−)=0: restricting a cocycle to T₁ gives a class in H¹(T₁,U₁)⊗U₂ fixed by T₂, which is zero. After correcting by a coboundary its values on T₂ are fixed by T₁, hence vanish. On the side summand U₂, a cocycle on T₁ vanishes (T₁ is perfect and acts trivially there), and the second side gives H¹(T₂,U₂)≅F₂. This dimension was certified by the 168-element replay in the actual tower. It follows that Aut(J)/Inn(J)≅C₂, and
```
Aut(J) ≅ ((U₁ ⊗ U₂) ⊕ L₂) ⋊ (T₁ × T₂).
```
The side summand has grown by one bit: the space of cocycles on U₂ is L₂ rather than its three-dimensional coboundary space.

This enlarged comparison group is complete. The swap is still forbidden (now the first-side fixed dimension is four and the second zero); duality is still forbidden on the first natural module and the second natural socle. The commutant again has only identity as a unit, including on L₂ since the extension is nonsplit and its two simple factors have scalar endomorphisms. The crossed summand still has no outer cocycles, and H¹(T₂,L₂)=0: in 0→U₂→L₂→1→0, the map from H⁰(T₂,1) to H¹(T₂,U₂) is an isomorphism exactly because the extension is nonsplit and H¹ is one-dimensional. Now H¹(T₂,1)=0 by perfectness, so the long exact sequence forces the claim. No appeal to a generic stabilization theorem is needed.

With the complete K and B factors of the actual analysis kept in place, this hypothetical split group has the same order as actual rung nine, but its complete successor is twice as large. Thus *composition factors, total size, and first centerless stage are not enough* to price this last automorphism step. The nonsplit extension changes whether a one-bit outer cocycle is available.
