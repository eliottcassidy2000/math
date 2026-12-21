# First genuine third ordinary rung at thickness 2p+1

The [completion bound through thickness 2p](https://github.com/eliottcassidy2000/math/blob/a47a08c1b62189a1505d823de860b74ab2f028af/research/hadamard-thick-affine-two-rungs-through-double-character-collision.md) is sharp. Set R=Z[y]/(p,y)^(2p+1), p≥5, A=R_add, and H=R^×⋊Aut_ring(R) on A. In the top degree define the **translation-invariant Frobenius correction**
```
w=(y^p−p^(p−1)y)^2.
```
Then g_b(v)=v+b v₂w, where v_i is the coefficient of y^i modulo p and b runs over F_p, is an order-p group of additive normalizers. Its intersection with H is trivial. Thus the third ordinary rung is strict at n=2p+1. This does not claim that rung three is complete.

## Why carry repair matters

Write U and Y for the initial forms of p and y in the associated graded. On degree 2p a substitution acts by Y↦aY+cU and fixes U. In characteristic p,
```
(aY+cU)^p−U^(p−1)(aY+cU) = a(Y^p−U^(p−1)Y).
```
Consequently σ(w)=a²w. This is a literal equality in R since all higher filtration vanishes. The bare y^(2p) would acquire two unwanted top-layer terms under a constant carry. The correction removes both at once. Also w≠0, is killed by (p,y), and its degree-two coefficient modulo p vanishes. So L(v)=v₂w has L²=0 and g_b⁻¹=g_(−b).

For any unit u, expand the conjugation:
```
g_b M_u g_b⁻¹(v)=u v+b(u₁ v₁+u₂ v₀)w.
```
Indeed coefficients are read in F_p, u acts on w by u₀, and the quadratic term vanishes. This is multiplication by u+b u₂w composed with the allowed substitution y↦y+(b u₁/u₀)w, since such a substitution shifts v by (b u₁/u₀)v₁w.

For any ring substitution σ, write σ(y)≡a y+c₂y²+… modulo p. Then (σ(v))₂=a²v₂+c₂v₁, while σ(w)=a²w. It follows that
```
g_b σ g_b⁻¹(v)=σ(v)+b c₂ v₁w.
```
This equals σ composed on its input side with y↦y+(b c₂/a²)w. Hence the conjugate of every generator of H is in H, and the same argument for −b proves normalization.

Finally g_b fixes 1 and y. The only element of H with this property is the identity: its multiplier is its image of 1 and its substitution is determined by its value at y. A nonzero g_b moves y². Characteristic translations in the second-rung affine group follow from the [coprime commutator test](https://github.com/eliottcassidy2000/abstract-structures/blob/972d043ecc2a64a8cdf73255c9a1328a903da49c/abstract-concepts/thick-affine-rails-complete-at-two-through-first-scaling-collision.md). The additive normalizer element gives an actual outer automorphism by conjugating H on the quotient and acting by g_b on translations; it cannot be inner since an inner automorphism acts on translations by an element of H. This exhibits a new genuine ordinary step, not just a marked symmetry.
