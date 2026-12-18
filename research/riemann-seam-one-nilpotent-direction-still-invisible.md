# One nilpotent direction still cannot see the Sylow seam obstruction

Strengthen the [all-field versus two-direction test](https://github.com/eliottcassidy2000/math/blob/89e5bf5cda44ca5e08faaf8d2ae08a639b70872f/research/project-zeros-frobenius-compatible-set-repair-not-infinitesimal.md). For a finite G acting linearly over F_p on V, with a pointwise fixed line L and quotient Q, suppose V(F_p)→Q(F_p) has a G-equivariant set section. Then there is a single natural G-equivariant set section on **all finite fields and all their dual-number rings** K[ε]/ε², with every F_p-algebra map between these objects allowed. In the 13-vertex seam this passes all one-direction tests, though the first-order two-direction test still fails. No assertion is made about higher powers of one nilpotent parameter.

## A homogeneous section on all field points

Work in the algebraic closure. Instead of choosing a lift of each vector orbit, choose a *line* over each orbit of lines ℓ⊂Q under G and Frobenius, mapping isomorphically onto ℓ. Let K be the minimal field of definition of ℓ. Choose a generator q∈Q(K) and some lift v. Lifts of the line are parametrized by the affine K-line of lifts v+dJ of q. The stabilizer H in G×Gal(K/F_p) acts on this affine line: if hq=c_h q, act on a lift by h followed by rescaling by c_h⁻¹.

Let H₀ be its subgroup with trivial Galois part. Its scalar action on the lift coordinate is a homomorphism to K*. The kernel acts trivially on the affine fibre: if a g fixing q translated a lift by nonzero bJ, expand the lift over F_p in a K-basis containing b. One coefficient vector would give (g−1)w=J over the base field, impossible by the assumed set section. Hence H₀ acts through a finite group of order prime to p. If its scalar action is nontrivial it has a common fixed point by averaging, and that point is unique (some nonidentity scalar fixes at most one point). Normality of H₀ then makes this point H-fixed.

Otherwise H₀ acts trivially, and the action factors through a cyclic Galois subgroup. A generator acts as d↦b+aσ(d). If its order in the cyclic quotient is t, its t-th power is the identity, so the relative norm of a is 1. Over finite fields choose u with aσ(u)=u: the map u↦u/σ(u) on K* has image the norm-one subgroup by counting. Rescale using u, leaving an additive affine action d↦b′+σ(d). Its t-th power says the relative trace of b′ is zero. The image of 1−σ is exactly the trace-zero space, so this action also has a fixed point.

Spread the selected lift line to its entire orbit. For a nonzero q choose the unique lift in the corresponding selected line; set s(0)=0. This gives one s that commutes with G, Frobenius and *all* scalars, including 0. It respects every finite field inclusion because each selected line is defined over the minimal field of its quotient line.

## The dual-number extension

Every F_p-algebra map between finite-field dual-number rings sends the coefficient field into the coefficient field and sends ε to cε in the target, for some c possibly zero. The field statement follows from the simple-root equation x^(p^m)=x (or uniqueness of lifting a root across a square-zero ideal). Maps to a field send ε to zero; maps from a field use just the coefficient embedding. Therefore

```
S_K(q₀+ε q₁)=s_K(q₀)+ε s_K(q₁)
```

is natural for all these maps: the nilpotent-coordinate requirement is homogeneity and field compatibility, not additivity. Equivariance is inherited from s. In the [13-vertex model](https://github.com/eliottcassidy2000/math/blob/1303b1d26a3c48ed7a07b50cdb96b90db5c8af9c/research/riemann-odd-prime-seam-sylow-fixed-edge.md), there is no linear split. With two square-zero directions, mapping (ε,η) to (ε,ε), or projecting either direction away, tests D(q+q′)=D(q)+D(q′), so any natural lift would force the missing linear split. This puts the first-order detection threshold at two independent directions, not at the first nilpotent object. It is a finite descent countermodel, not an actual shtuka.
