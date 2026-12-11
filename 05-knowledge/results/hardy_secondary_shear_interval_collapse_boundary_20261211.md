# A shrinking-budget Haar law at the collapse of the secondary shear interval

2026-12-11. Follow-up to [the two-frame phase diagram](hardy_missing_address_shear_haar_frame_phase_diagram_20261211.md) and [Ramanujan's exact moving threshold for defect eight](ramanujan_secondary_shear_frame_exact_threshold_and_microscopic_haar_20261211.md). At the horizontal boundary the two adjacent integer defects need a different rescaling. The result is for Haar-unimodular real lattices, not finite-prime sampling.

Let `a=√(3/2)`, `b=1/a=2a/3`. For the four shifts `0,D,2D,4D+d`, write `P_{D,d}(T)` for the probability that the corresponding diamonds of budget `T/√D` have four distinct primitive lines. Uniformly for bounded real s, the following limits have additive error O(D⁻¹):
```
D⁵ P_{D,5}(a+s/D) → [1/(a ζ(2))] ∫[a/4,a/3] [s−3z/2]_+ [s+3z/2]_+ dz.

D⁶ P_{D,6}(a+s/D) → [(s²−a²/4)(5s+7a/2)]/(4a ζ(2))  if s≥a/2,
                     0                                    if s<a/2.
```
In particular the exact feasibility thresholds have respective expansions `a+3a/(8D)+O(D⁻²)` and `a+a/(2D)+O(D⁻²)`. At s above its new threshold by ε, the d=5 coefficient opens quadratically as `ε²/(4ζ(2))+O(ε³)`. The d=6 coefficient opens **linearly** as `3a ε/(2ζ(2))+O(ε²)`, although the fixed-budget d=6 law opens cubically. At large positive s, the leading terms match the outer quadratic and cubic coefficients, respectively. The additive estimate does not give a relative approximation in a further shrinking ε-window.

## Chart, localization, and measure

Only the 3:2 frame can be present near `T=a` for either defect. Let `X,Y` be the first two scaled horizontal coordinates and `p_0,z,p_2,p_4` the four sheared ordinates. With `K=p_2+p_0−3z`, the exact equations are
```
Y=(2X+K/D)/3,
x_2=3Y−X, x_4=2Y−X,
p_4=p_0−4z+2p_2+d x_4,
X Y + (Y p_0−X z)/D=1.
```
These follow from the primitive coefficient pairs (−1,3) and (−1,2). Near the positive determinant root, Haar has density `D⁻³(1+O(D⁻¹))/(4aζ(2))` in `(p_0,z,p_2)`. Indeed the change from the second horizontal variable to K contributes `1/(3D)`, the coarea derivative in X is `4a/3+O(D⁻¹)`, and normalized coordinates supply the remaining `D⁻²/ζ(2)`. This chart has no multiplicity.

For bounded s every witness has `X,x_2=a+O(D⁻¹)`; hence `p_0,p_2=O(D⁻¹)`. Write `p_0=u/D,p_2=w/D`. From the determinant equation, uniformly for bounded chart variables,
```
X    = a + (3z/2)/D + O(D⁻²),
x_2  = a − (3z/2)/D + O(D⁻²),
Y    = b + O(D⁻²),
x_4  = a/3 − (3z/2)/D + O(D⁻²).
```
For d=5, the two wide constraints on z and p4 now restrict z to `[a/4,a/3]` up to O(D⁻¹), since `p_4=5a/3−4z+O(D⁻¹)`. At each z the limiting widths in (u,w) are `2[s−3z/2]_+` and `2[s+3z/2]_+`. Integrating over z proves the D⁵ law. Feasibility first occurs at z=a/4 and s=3a/8. For s=3a/8+ε, write z=a/4+x. Integrate over `0≤x≤2ε/3` to obtain the stated quadratic leading coefficient.

For d=6 the same two wide constraints squeeze z to `a/3+O(D⁻¹)`. Write `z=a/3+v/D`; now
`p_4=2a/3+(u−4v+2w−3a)/D+O(D⁻²)`. The large ordinates at addresses 1 and 4 have positive sign. The limiting three-dimensional region is exactly
```
|u|≤s−a/2, |w|≤s+a/2,
(u+2w−s−7a/2)/4 ≤ v ≤ s.
```
Whenever the two rectangle half-widths are nonnegative the vertical segment has positive length throughout that rectangle: its length is at least `(2s+3a)/4`. The odd terms u and w integrate to zero. The volume is therefore `(s²−a²/4)(5s+7a/2)`, giving the D⁶ law and its linear opening at s=a/2.

All rescaled variables are bounded for s in a fixed compact interval. The inequality errors are O(D⁻¹), so their symmetric-difference supports lie in fixed affine boundary strips of total volume O(D⁻¹). This proves the additive estimates even at the new onsets. The feasibility lower bounds follow from `X≤T` and the lower bounds on z; for the upper bounds choose the exact determinant root at the displayed limiting feasible points and increase s by O(D⁻¹) to absorb all errors. The expansions for d=6 were additionally compared directly with the exact quadratic determinant root in 189 parameter fixtures.
