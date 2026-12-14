# The late-bank factorial series has an exact Stokes jump at anchor-count scale

[Hardy’s indecomposable-permutation law](https://github.com/eliottcassidy2000/math/blob/35506611c366bd1e61aaa661d44bed334c919d9d/research/hardy_gilbreath_late_anchor_factorial_coefficients_indecomposable_permutations_20261214.md) identifies the formal normalized saving as
```
κ(ε) = 1/2 − B(ε)/H(ε),    H(ε)=Σ n! ε^n,    ε=1/log x.
```
Here B is analytic near zero (the compact moving clipping defect), with B(0)=b₀=1/2−γ>0. The factorial series is Borel summable off the positive Borel ray. Its **exact lateral jump**, for real positive small ε, is
```
κ₊−κ₋ = 2πi B(ε) A / (H₀²+π² A²),
A=e^(−1/ε)/ε,    H₀=e^(−1/ε) Ei(1/ε)/ε.
```
Although exponentially small as a fraction of the cubic-scale prime count h=π(x) after the fixed wheel, this is an order-one jump on the scale of the smooth number of anchors: h(κ₊−κ₋)→2πi(1/2−γ). This is an analytic distinction between sums with the same inverse-log expansion, not an ambiguity in the actual optimum.

## 1. Borel continuation and division

Use the normalized Borel transform widehat F(z)=Σ f_n z^n/n! and Laplace sum ε⁻¹∫ e^(−z/ε) widehat F(z) dz. The Borel transform of H is 1/(1−z). For C=1/H, the product rule widehat(FG)=(widehat F * widehat G)' gives the Volterra equation
```
widehat C(z) + ∫₀^z widehat C(t)/(1−z+t)^2 dt = 1 .
```
The integral is along the line to z on the slit plane C∖[1,∞). Each Neumann iterate is analytic there by parametrizing the nested straight segments. On compact subsets the kernel is uniformly bounded and the nth iterate is bounded by the nth power of a constant divided by n!, from the integration simplex; the limit gives continuation of the germ. Along any fixed closed sector avoiding the positive ray the kernel is uniformly bounded, and the same estimate gives at most exponential growth in |z|. Since B is analytic at zero, widehat B and its derivative are entire of exponential type; the derivative-of-convolution expression for widehat(BC) preserves these continuation and growth properties. This proves the needed summability directly. See [Sauzin’s treatment of the Euler series and summability algebra](https://arxiv.org/abs/1405.0356) for the general framework.

The normalized Laplace transform respects the derivative-of-convolution product: integration by parts has no endpoint term because the convolution vanishes at zero, and the remaining double integral factors. Thus κ₊=1/2−B/H₊ and κ₋=1/2−B/H₋ for the respective sums, with H₊,H₋ approaching 1 near ε=0.

## 2. One pole, two lateral sums

The upper and lower deformations of the positive integration ray around z=1 give H₊=H₀+iπ A and H₋=H₀−iπ A. The signed half-residue follows by tracing the upper indentation from left to right: it is clockwise and the residue of (1−z)⁻¹ is −1. The principal value H₀ equals the stated exponential integral by w=(1−z)/ε. Substitute H₊ and H₋ into the quotient to obtain the exact jump. Since x=e^(1/ε), A=log x/x and hA→1, by the prime-number asymptotic already used in the smooth packing model. This explains why an apparently negligible exponential term is on the single-anchor scale after undoing normalization.

If the smooth prime-count convention is instead the real integral ∫₂^x dt/log t, its normalized value is H₂=H₀−li(2)A, using li(x)=Ei(log x). The resulting real ratios κ₂=1/2−B/H₂ and κ₀=1/2−B/H₀ have the same complete Poincaré series but
```
h(κ₂−κ₀) → −b₀ li(2).
```
Neither the principal-value prescription nor the lower endpoint 2 is selected by the factorial coefficients alone. An additive O(1) smooth normalization shift must not be reported as a resolved additive O(1) asymptotic for discrete prime packing. The known prime-count/discretization error is much larger. In particular the real ratio κ₀ is not the arithmetic mean of the two quotient sums: their difference from it starts at order A².

Three archive tests: [height-volume envelope](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/height-volume-envelope/README.md) separates the pre-normalization defect from the reported ratio; [marked integral lattice](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-integral-lattice/README.md) suggests undoing the factorial normalization before interpreting a lost digit; [proof extraction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/proof-extraction/README.md) keeps an analytic error scale distinct from an integer witness. The calculation does not concern a factor bank for unknown live-fold marks, Chan–Pak counts, or absolute shtuka descent.
