# A weak expansion across all Ferrers quantile jumps

[Euler's fixed-phase and jump-layer limits](https://github.com/eliottcassidy2000/math/blob/3fe3525cfa7b377a67e633103be3e1ed82ea0be0/research/euler-ferrers-quantile-next-order-jump-layer.md) are not uniform in phase. They do, however, have an exact phase-averaged replacement. Let R be the same remainder after subtracting the quadratic and J(s)/6 terms. Write
```
σ=3^(−n),  δ=(3/8)^n,  s=σv,  H_n(v)=8^(2n)R(σv).
```
For any C³ test function φ compactly supported inside the phase interval (1/3,1), all integrals over v give
```
∫ φ H_n = ∫ φ (1+2σv) Q²/16
         − δ ∫ φ' Q³/64
         + δ² ∫ φ'' (3Q⁴/1024)
         + O_φ(δ³+σδ).
```
Since σ/δ=(8/9)^n tends to zero, this gives both the first and second weak jump corrections after subtracting the exact frozen-in-phase term. In particular the first excess has limit measure D(Q³)/64 after division by δ. This measure is atomic, with mass [Q(v+)³−Q(v−)³]/64 at a ternary jump. At v=2/3 the mass is **2015/23887872**. This describes phase-averaged cost in the synthetic Ferrers model, not prime data.

## Proof: translate under the test function

Put q(v)=Q(v)/8 and a_n(v)=1/[2(1+2σv)]. Confinement and scaling from [the earlier remainder bound](https://github.com/eliottcassidy2000/math/blob/313d6e256298d3889486fafde0dc340010b461a0/research/gilbreath-ferrers-quantile-threshold-fractal-correction.md) give, on compact phase windows,
```
H_n(v)=4∫_0^M [q(v+3δw)−a_n(v)w]_+ dw,
```
with a fixed M containing the entire nonzero w range for all sufficiently large n. Without the shift in q the integral is 2q(v)^2/a_n(v)=(1+2σv)Q²/16.

In the *difference* of shifted and unshifted integrals, the coefficient a_n can be replaced by 1/2 with integrated error O_φ(σδ), not merely O_φ(σ). In fact, let u range from q(v) to q(v+3δw). The change in the difference of positive parts is the integral in u of the difference of the two indicators that u exceeds a_n(v)w and w/2. This is supported where w is within O(σ) of 2u. For each fixed u, monotonicity confines the eligible v to an interval of length at most 3δM: it crosses the threshold where q first reaches u. Threshold values belonging to flat pieces are an at most countable exceptional set of u and do not affect the integration. Integration over (v,w,u) proves the bound. Compact support keeps the translations inside the phase interval.

Now freeze a at 1/2 in the difference. Substitute v+3δw for v in the shifted part; only the test function moves. Expand φ(v−3δw)−φ(v) through degree two. No derivative of the discontinuous quantile is taken in this step. Use
```
∫_0^(2q) w^j(q−w/2) dw = 2^(j+1) q^(j+2)/[(j+1)(j+2)].
```
At j=1 the coefficient is −8q³=−Q³/64; at j=2 it is 12q⁴=3Q⁴/1024. The compact interval in w bounds the third-order error. The first measure is purely atomic: every complementary gap of the Cantor support produces one quantile jump, and these gaps account for the entire support interval length, since the level-n surviving length is multiplied by (3/8)^n. Cubing, a Lipschitz map on the compact range, gives no new continuous variation. The second coefficient is the distributional derivative of the corresponding jump measure, not a positive measure of its own.

## Three archive comparisons

* [Circular-run contraction](https://github.com/eliottcassidy2000/abstract-structures/blob/34ec11740affb68b230cc629a5d9a6d294a8be17/abstract-concepts/circular-run-contraction-and-boundary-budget.md) teaches why retaining named boundaries matters: here the first weak read retains the jump locations and replaces each layer by its integrated mass.
* [Golden alternation transport](https://github.com/eliottcassidy2000/math/blob/f7324d6115ff93576330394105229b414b11549d/05-knowledge/results/amm12592-golden-transient-bound-boxeph.md) moves an operator to the readout side. The concrete analogue here is translation onto the smooth test, not formal differentiation of the quantile.
* [The arc-width discharge lemma](https://github.com/eliottcassidy2000/math/blob/ff4d8152bb92a45bd367b6bac6110dcd70803152/01-canon/theorems/THM-526-lrc-arc-width-lemma-large-stranger-discharge.md) motivates sizing the exceptional window rather than counting jumps. The two widths O(δ) and O(σ) multiply here, allowing the second weak coefficient to survive.
