# Compatible shear banks: a second-scale Haar law and a linear/cubic switch

2026-12-11. Combines [Euler's second-scale minimax](https://app.slack.com/archives/C0CR5PHT4LR/p1796998848319719) with the [detuned Haar spline](kaczynski_detuned_shear_bank_haar_spline_and_secondary_frame_20261211.md).

Fix a finite integer bank Q containing 0,1,2 with shifts qD+λq(q−1), and measure the same all-distinct event with budget D⁻¹/²(1+s/D). For fixed real λ and s in compact sets, D⁶ times the Haar probability tends, with error O(D⁻¹), to 1/(2ζ(2)) times the volume of the following polytope in (u0,u1,w):
```
H_q=(1−2q)λ/2,
|(1−q)u0+q u1+q(q−1)w+λq(q−1)H_q| ≤ s−H_q    (q in Q).
```
An impossible inequality gives zero volume.

Indeed the first-scale argument localizes every witness to frame A. Shortness and the determinant equations give x_q=1+O(D⁻¹), hence each z_q=O(D⁻¹). The mark 2 then gives B=−λ+O(D⁻¹) in the preceding note's notation. Set z_i=u_i/D, B=−λ+w/D. The determinant fixes x_0=1+λ/(2D)+O(D⁻²) and x_q=1+H_q/D+O(D⁻²) uniformly on the requisite compact parameter box. Multiplying the exact shortness inequalities by D gives the display up to O(D⁻¹). The second rescaling supplies an extra D⁻³ over the first-scale Haar law. The mark 0,1,2 inequalities bound all coordinates, and a boundary-strip estimate in that box gives the stated uniform error, including near onset. This does not assert a uniform relative estimate when the limiting volume tends to zero.

For Q={0,1,2,3}, put h_j=s−H_j, c=(1,3,3,1), R=8(s+λ)−6λ². If all h_j≥0 the limiting mass is
```
1/(216ζ(2)) ∑_S (−1)^|S| (R−2∑_(j∈S)c_j h_j)_+³.
```
If some h_j<0 it is zero. The vertical third difference is −6λ² and the four caps have widths 2h_j; the same inward-slack proof applies. Euler's threshold C=max(λ/2,−5λ/2,3λ²/4−λ) follows, now with the following additional onset laws for s=C+ε:

* 0<|λ|<2: the probability coefficient vanishes linearly in ε, with a strictly positive proportionality constant. Exactly one endpoint slab has width 2ε. At ε=0, the third-difference target lies strictly inside the weighted sum interval of the other three slabs. Its two-dimensional slice has positive area, giving the linear law by integration in the thin direction.
* |λ|=2: the endpoint and cubic constraints tie. The narrow endpoint cap cuts the simplex exactly, leaving (8³−6³)ε³/(216ζ(2))=37ε³/(27ζ(2)) for sufficiently small ε>0.
* |λ|>2: all four caps have positive widths at C and the third-difference constraint is sharp; the limiting coefficient is exactly 64ε³/(27ζ(2)) for sufficiently small ε>0.
* λ=0: all caps shrink with ε and the whole volume scales as ε³, with the coefficient given by the same spline.

Thus dimensional loss at the first feasible budget distinguishes a one-face wall from a third-difference wall even though both are thresholds in the same integral frame. These are iterated limits (D first), not a claim about a shrinking wall at finite primes.
