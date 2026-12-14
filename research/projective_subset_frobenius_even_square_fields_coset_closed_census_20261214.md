# Frobenius on projective subset orbits over all even square fields

Let q=2^e, Q=q², n=Q+1, G=PGL₂(F_Q) and σ:x↦x^q. Extend the [F16 exact census](https://github.com/eliottcassidy2000/abstract-structures/blob/bee20fdc922602f497a8fcbe9da146d2be28f73a/cards/marked-ray-escape/frobenius-orbit-census.md). For each row below form the fixed-subset polynomial ∏(1+z^ℓ) over its cycle lengths ℓ. The weighted average over Gσ counts projective subset classes fixed by σ, by twisted Burnside; the ordinary G average counts all classes. Their difference divided by two counts exchanged pairs at every size.

| Type in Gσ | Parameters | Cycles (ℓ^u means u cycles of length ℓ) | Weight |
|---|---|---|---:|
| Field involution | — | 1^(q+1), 2^((Q−q)/2) | 1/[q(q²−1)] |
| Additive | — | 1, 4^(Q/4) | 1/q |
| Split | d>1 dividing q−1 | 1², d^((q−1)/d), (2d)^(q(q−1)/(2d)) | φ(d)/[2(q−1)] |
| Nonsplit | d>1 dividing q+1 | 2, d^((q+1)/d), (2d)^((Q−q−2)/(2d)) | φ(d)/[2(q+1)] |

**Explicit representatives.** The field involution centralizer is PGL₂(F_q). The additive representative x↦x^q+a with trace(a)=1 squares to translation by 1. Its centralizer in G consists of translations by F_q, and it has one fixed point at infinity, with all other cycles of length four.

For the split case let f(x)=a x^q with norm(a)=λ∈F_q* of order d>1. The square multiplies by λ, so on the nonzero points cycle lengths are d or 2d. The involution f^d fixes q−1 nonzero points, by the multiplicative equation for x^(q−1). A commuting projectivity must centralize multiplication by λ; since λ≠λ^(−1), it fixes the two axes separately, and a commuting scale lies in F_q*. In the nonsplit case the coordinate change x↦(x−θ)/(x−θ^q) for θ outside F_q changes σ into x↦1/x^q. Here choose f(x)=a/x^q with a/a^q=λ of order d>1 in the norm-one group. The square again multiplies by λ. The involution f^d has q+1 nonzero fixed points by the norm equation x^(q+1)=a' for some a'∈F_q*. The two axes form a separate 2-cycle. Its commuting scales satisfy c^(q+1)=1. In either family inversion exchanges λ and its inverse, and distinct multiplier pairs have nonconjugate squares. The class weights just computed sum to one, exhausting the coset.

For the ordinary average the rows are identity (weight 1/|G|), unipotent (1,2^(Q/2), weight 1/Q), split (1²,d^((Q−1)/d), weight φ(d)/[2(Q−1)] for d>1 dividing Q−1), and nonsplit (d^((Q+1)/d), weight φ(d)/[2(Q+1)] for d>1 dividing Q+1). The ordinary split and nonsplit weights count inverse pairs of multipliers and divide by their torus centralizers. At q=4 the twisted table recovers the independent coset counts 68,1020,1360,1632 in the indicated order.

## First move and central-size behavior

At size four there are exactly **((q−2)^2−4·1[2 divides e])/12 exchanged pairs**: the ordinary anharmonic S3 average on cross-ratios F_Q minus {0,1} gives (Q+2)/6 projective classes. For the σ-twisted average the identity contributes q−2, each of the three involutions contributes q (for inversion solve x^(q+1)=1 and omit 1), and the two order-three transforms contribute two each iff e is even. Indeed, applying σ twice forces a solution of an order-three transform to be fixed by it, hence a root of x²+x+1; those roots lie in F_q precisely when e is even. The fixed count is (4q−2+4·1[2 divides e])/6. Thus q≥8 first moves classes at size four, while q=4 is size-four blind and q=2 is trivial.

For s/n→α∈(0,1), write F_s for fixed classes and N_s for all classes. Then log(F_s/N_s)=−(n/2)H(s/n)+O_α(q+log n), with H the binary entropy in natural logs. For the upper bound take z=√(s/(n−s)) in each coset row, use 1+z^ℓ≤(1+z²)^(ℓ/2) for ℓ≥2, and note that at most q+1 singleton factors cost exp(O(q)). Extracting a positive coefficient by evaluating at z yields exp((n/2)H(s/n)+O(q)). The field-involution row gives a matching lower exponential rate: select zero or one singleton for parity, then choose all other sites in pairs, and include its polynomially small weight. Ordinary N_s lies between binom(n,s)/|G| and binom(n,s). Thus the fixed fraction has precisely the claimed entropy exponent. This is a finite field orbit comparison, not unframed Frobenius.
