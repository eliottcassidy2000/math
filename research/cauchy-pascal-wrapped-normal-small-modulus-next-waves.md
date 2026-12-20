# The second heat wave first changes carry TV at order seven

For the [critical wrapped-Gaussian carry profile](https://github.com/eliottcassidy2000/abstract-structures/blob/674649eb0d2727978b15f6c435fbb5b2d6813986/abstract-concepts/pascal-fixed-row-carry-residue-critical-profile.md), let c be modulus divided by the carry standard deviation. Complement the [sharp large-c wrap correction](https://github.com/eliottcassidy2000/math/blob/9944204f11cdee4a5873513a7e22cb5f99257daa/research/nemenyi-pascal-wrapped-normal-sharp-large-modulus.md) with the other endpoint. Write q=exp(−2π²/c²). As c→0, the TV distance from uniform is
```
(2/π) [q + (1/2)q^7 − (1/3)q^9 − (5/8)q^13 + (3/2)q^15 + O(q^19)].
```
The second Fourier wave has amplitude q^4 but does **not** appear directly in TV. Its first effect is q^7 because it moves the boundary of the positive region; the third wave contributes directly at q^9. The formula is for the limiting wrapped density, not a uniform finite-row asymptotic.

## Exact crossing formula and expansion

Rescale to angle θ. The difference from uniform is 2F(θ), F(θ)=∑_{n≥1}q^{n²}cos(nθ). For small q it has exactly one crossing θ_*=π/2+δ on (0,π). Indeed F/q converges to cos θ in continuously differentiable norm; all crossings lie in any fixed small neighborhood of π/2, where its derivative is strictly negative. The density is even, so
```
TV = (2/π) sum_{n≥1} q^{n²} sin(n θ_*)/n.
```
The crossing equation divided by q is
```
−sin δ − q^3 cos(2δ) + q^8 sin(3δ) + q^15 cos(4δ) + O(q^24)=0.
```
Consequently δ=−q³+(11/6)q⁹−3q¹¹+O(q¹⁵); the linear derivative remains bounded away from zero, justifying the remainder by substitution. For the integral it suffices to evaluate at δ=−q³: the derivative in δ vanishes at the true crossing and the second derivative is O(q), so the resulting error is O(q·q^18)=O(q^19). At δ=−q³, the n=1 and n=2 integrated terms give q+(1/2)q^7−(5/8)q^13+O(q^19). The n=3 term gives −q^9/3+(3/2)q^15+O(q^21). The fourth integrated term starts at q^19 due to the zero of sin(4θ) at π/2, and the remaining terms are O(q^25). This isolates the boundary effect rather than bounding the discarded waves by their uniform magnitude.
