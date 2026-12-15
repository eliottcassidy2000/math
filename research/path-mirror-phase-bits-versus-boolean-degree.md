# Exact degree versus retained bits for the path–mirror phase

This extends the [sharp quadratic result at five](https://github.com/eliottcassidy2000/math/blob/41b2dc818145e3bda480582db3f159d640a11427/research/order-five-equivariant-splice-quadratic-sharp.md) and the [binary-matrix splice](https://github.com/eliottcassidy2000/math/blob/c5e62ab41f417b01aa26e55d62b66a0491c69c76/research/path-mirror-binary-matrix-splice-and-equivariant-phase-bit.md). We work in the chart retaining its entire disagreement vector. If the physical mirror cube lacks room for the vector, this theorem applies before further compression; it does not assume such a compression exists.

Let x,d∈F₂^q, q≥1, with reflection (x,d)→(x+d,d). Encode by a reflection-invariant base (d,B(x,d)), plus k≥1 binary phase bits F(x,d). Require injection and B(x,0)=x, F(x,0)=0. Measure Boolean degree by maximum algebraic-normal-form degree among output coordinates, without charging the cost of evaluating their inverses. **The exact minimum degree is max(2,ceil(q/k)).** In particular a single phase bit takes degree q for q≥2; conversely quadratic encoding needs exactly ceil(q/2) phase bits.

## Lower bound

The invariant base cannot be affine: any linear term in x must annihilate all d by invariance, contradicting B(x,0)=x. For each phase coordinate define δ_j(d)=F_j(d,d)+F_j(0,d). It has degree at most D if the encoding has degree D, by substitution of linear variables, and δ_j(0)=0. At each d≠0 at least one δ_j(d) is 1 since (0,d) and (d,d) have identical invariant base and must be distinguished. Their Boolean OR therefore equals OR(d₁,…,d_q), which has degree q. A product expansion of OR(δ₁,…,δ_k) has degree at most kD. Therefore kD≥q. This lower bound does not assume how the output involution acts on phase bits.

## Construction

Identify the q-bit space with F_(2^q) through a fixed binary basis. Use the **quadratic** invariant
```
B(x,d) = (x²+dx)^(2^(q−1)).
```
Squaring or its inverse is F₂-linear, so only dx is quadratic. The difference for x→x+d vanishes identically. At d=0, B=x. At d≠0 the map in x is F₂-linear, with kernel exactly {0,d}: before inverse squaring the polynomial is x(x+d). Thus its only aliases are reflection pairs, at every size, with no pivot choice.

Partition the disagreement coordinates into at most k blocks of size s≤ceil(q/k), and put unused phase coordinates to zero. Use a binary basis in each block to identify it with F_(2^s); write X,D for the x and d coordinates there. Let λ be any F₂-linear functional with λ(1)=1. Define this block’s phase as λ(X D^(−1)) when D≠0 and zero when D=0. For s≥2, inversion extended by zero is exponent 2^s−2, of binary weight s−1, so its degree is at most s−1 as a product of linear Frobenius maps. The phase has degree at most s. For a one-bit block take XD of degree two. The phase increments by 1 exactly when its block meets supp(d); when d≠0 at least one does so. Hence the full encoding is equivariant for the output action that toggles the phase vector on the nonempty blocks of d, and injective. It fixes the literal common face.

The construction separates two operations: taking a two-to-one invariant is a quadratic norm, while detecting which of several disagreement coordinates is live is a Boolean covering problem. The cubic and higher terms in a single phase bit pay only for that second job. Compare [finite-field chirp trace recovery](https://github.com/eliottcassidy2000/math/blob/460f9edf3b5f6bc28a510af68401b680c936e510/01-canon/theorems/THM-2356-finite-field-chirp-gram-tomography-and-bockstein-pairing.md), [Rule 30 quadratic read rigidity](https://github.com/eliottcassidy2000/math/blob/460f9edf3b5f6bc28a510af68401b680c936e510/05-knowledge/results/rule30_two_wing_left_trace_pair_quadratic_rigidity_20261211.md), and [the Gilbreath Gold projection barrier](https://github.com/eliottcassidy2000/math/blob/460f9edf3b5f6bc28a510af68401b680c936e510/05-knowledge/results/kaczynski_gilbreath_gold_projection_barrier_83_linear_audit_20261213.md). This is a control theorem for the reflection chart, not a descent result for the actual prime array.
