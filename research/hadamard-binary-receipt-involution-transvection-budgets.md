# Two arbitrary tests, three involutions, or d transvections

[Lagrange's two-change result](lagrange-binary-wreath-two-basis-tests-central-receipts.md) asks for a family of changes of basis on V=F₂^d whose common commutant in End(V) consists of scalar maps. This is the comparison that leaves one central bit in the sixth tournament rung. If the comparisons themselves must be reversible one-step involutions, the exact budget is **three** for d≥3. If they must be elementary transvections, it is **d** for d≥2.

## Two involutions cannot do it in dimension at least three

Let A²=B²=1 and T=AB. Conjugation by either A or B sends T to T⁻¹, so T+T⁻¹ is in the common commutant. If that commutant were scalar, T+T⁻¹=cI, where c is 0 or 1. If c=0 then T²=1 and A,B commute; a nonidentity one is already a nonscalar in the commutant. If both are the identity the conclusion also fails.

If c=1 then T²+T+1=0, so T equips V with an F₄-vector-space structure by multiplication by a primitive cube root. A acts semilinearly by the squaring automorphism of F₄. Its fixed F₂-space W provides an F₄-basis of V by elementary descent: for any v, both v+Av and ωv+ω²Av are fixed, and these two expressions solve for v; if a relation among F₂-independent fixed vectors has coefficients a+ωb, subtract its conjugate to get the relation with coefficients b, then the relation with coefficients a. Thus the commutant of A and T is End over F₂ of W, extended from W to V. When d≥3 this case has even d≥4, so that commutant is not scalar. As B=AT, the same holds for A and B.

## Three comparisons suffice

The coordinate d-cycle is the product of the two index reversals j↦−j and j↦1−j on indices modulo d. Use both reversals and the transvection I+E₀₁. A map commuting with the transvection preserves its one-dimensional image F₂e₀; if it also commutes with the d-cycle, it is determined by whether e₀ maps to zero or e₀, hence is scalar. These are three involutions. In dimension two the cycle itself is one involution and just it and the transvection suffice.

## Elementary comparisons cost exactly d

Write any r selected transvections as I+u_iφ_i. If r<d, choose a nonzero u in the common kernel of the φ_i and a nonzero ψ vanishing on the span of all u_i. The rank-one map uψ commutes with each transvection (its products with their nilpotent parts are zero) and is nonscalar for d≥2. Hence at least d are needed.

For the upper bound take I+E_{i,i+1} along a directed d-cycle. Commuting with these maps forces preserving every coordinate line, hence a diagonal map; each directed edge forces equality of the neighboring diagonal coefficients. The only possibilities are the scalars.

At d=4, the budgets 2,3,4 correspond to allowing general basis changes, reversal-type involutions, and single elementary moves. This is a marked algebraic read budget, not a runtime claim or a bound on the number of ordinary automorphism rungs.
