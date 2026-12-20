# The full-phase Ferrers average has a fractional wrap correction

The [interior weak expansion](https://github.com/eliottcassidy2000/abstract-structures/blob/feeee60c5147fba8adf418a5cfeeb1ace302e120/abstract-concepts/gilbreath-ferrers-exact-affine-pullback-all-weak-orders.md) supports integer powers of the layer width. The full phase integral does **not** have that expansion. After the cubic endpoint term and the mixed slope term, there is a nonconstant, logarithmically periodic correction at fractional order (\delta^{1+\beta}), with (2<1+\beta<3).

Use the [quantile threshold model](https://github.com/eliottcassidy2000/math/blob/313d6e256298d3889486fafde0dc340010b461a0/research/gilbreath-ferrers-quantile-threshold-fractal-correction.md). Put α=1/3, b=1, σ=3^(−n), δ=(3/8)^n, β=log_3 8, A(v)=1+2σv. As in [Littlewood's first full-phase term](https://github.com/eliottcassidy2000/math/blob/e55f012fdc63f6c18284d3152941b165e17d1d48/research/gilbreath-ferrers-quantile-jump-layer-averaged-measure.md), extend Q to Q*(u)=8Q(u/3) near phase one, and write q=Q*/8. Let H_n=8^(2n) R(σv), and let J₂(t)=∫₀ᵗ∫₀ᵘ Q(x) dx du. The **unnormalized** full phase integral is
```
∫_(1/3)^1 H_n(v) dv
 = ∫_(1/3)^1 A(v) Q(v)^2/16 dv
   + (175273/23887872) δ
   + (587905/20155392) σδ
   + [J₂(7δ/12) − J₂(7δ/96)]/(6δ)
   + O(σ²δ + σδ² + δ^(2β+1)).
```
All three error terms are o(δ^(1+β)) on these scales. There is **no pure δ² term**. For the uniform phase *mean*, multiply everything by 3/2. This model result concerns synthetic Ferrers transport, not actual prime gaps.

## Proof by affine pushforward with both ends left in

The [uniform one-cut formula](https://github.com/eliottcassidy2000/abstract-structures/blob/052321735a0bdc15ea7b45a2b5bbd1ba4d1b85f5/abstract-concepts/gilbreath-ferrers-uniform-one-jump-quantile.md), with the exact slope 1/(2A) from the threshold model, gives
```
H_n(v) = 4∫ A(v)[q(v+3δz A(v))−z/2]_+ dz.
```
The z-integral has a common finite support. For each z put u=v+3δz A(v). The Jacobian is 1+6σδz, and A(v)=A(u)/(1+6σδz). Thus the full average is exactly
```
4∫ [1+6σδz]^(-2) dz
  ∫_(α+3δz A(α))^(b+3δz A(b)) A(u)[q(u)−z/2]_+ du.
```
Split the inner integral into the fixed band [α,b], plus its right sliver, minus its left sliver. The fixed band gives the exact baseline and the Jacobian correction −32σδ∫q³, up to O(σ²δ). This uses ∫ z(q−z/2)_+ dz=2q³/3.

At either endpoint e in {α,b}, digit self-similarity gives **exactly** q(e+h)=η_e+Q(h)/8 for all small h≥0. Here η_α=7/576, η_b=7/72. The constant piece of the sliver contributes 8δ A(e)²η_e³ up to O(σδ²). To linearize its tail, keep Q(h)/8 when z<2η_e and zero when z>2η_e. The omitted region beyond 2η_e has z-width O(δ^β), excess height O(δ^β), and h-width O(δ), so its area contributes O(δ^(2β+1)), uniformly over all the small jumps. In this tail contribution the A and Jacobian factors and A(e) in the upper limit can be replaced by 1 at cost O(σδ^(β+1)). Integrating first over h gives
```
(1/2)∫_0^(2η_e) J(3δz) dz = J₂(6η_eδ)/(6δ).
```
Subtract the left sliver. The cubic coefficient is 8(η_b³−η_α³), and the mixed coefficient is 32[bη_b³−αη_α³−∫_(α)^b q³]. To evaluate the latter, uniform independent ternary digits in Q give mean 1/9 and variance 14/2187, with symmetry about the mean. Hence ∫₀¹ Q³=23/6561, and the first phase panel contributes its 1/1536 share by scaling. These yield the displayed rationals.

## Why the last coefficient really oscillates

J₂(t/3)=J₂(t)/72, so P(t)=J₂(t)/t^(β+2) is multiplicatively 3-periodic. It is nonconstant: a pure power J₂ would have a continuous second derivative on the interior, whereas Q has jumps. The normalized fractional term is
```
[c_b^(β+2)P(c_b δ) − c_α^(β+2)P(c_α δ)]/6,
with c_b=7/12, c_α=7/96.
```
If this were constant, subtracting an appropriate constant from P would give a bounded periodic function whose shift by the factor eight equals itself times a fixed scalar of modulus strictly less than one. Taking the supremum over a period forces it to vanish. Thus the fractional term is nonconstant. The phase of δ=(3/8)^n is dense modulo the multiplicative period, since log_3 8 is irrational. Its normalized coefficients accumulate on the full range of a continuous nonconstant periodic function.

This combines three already distinct mechanisms: the [interior affine test pullback](https://github.com/eliottcassidy2000/math/blob/9e43eab3f952b444d04428f23f8f480862adfb11/research/euler-ferrers-quantile-exact-weak-kernel.md) moves the Jacobian onto the phase average; the [discarded digit-tail correction](https://github.com/eliottcassidy2000/math/blob/4b105ff5aac2082517dbc5e6dfc0e4b9667e0bdb/research/cauchy-ferrers-jump-secondary-cantor-phase.md) controls the new activation strip; [the frozen-core cut example](https://github.com/eliottcassidy2000/math/blob/237df4fea0270e4601af550ce8c334c568f9afaa/research/weil-gilbreath-fixed-core-all-endpoint-cooling-chambers.md) is a reminder to keep both ends separately rather than infer one edge from an unmarked average. The wrap here contributes already at first order and again at the fractional order.
