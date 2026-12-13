# A second-order locator for diluted masked reliability crossings

**Status: PROVED in the local two-error rate model.** Take the equal-cut duplicates with M common blocks from the [arbitrary crossing construction](https://github.com/eliottcassidy2000/math/blob/bb13b7bc7a96eb1d5e450d30108c773e986b34fc/research/littlewood_masked_reliability_arbitrary_crossings_and_sharp_support_20261213.md). Let F_+,F_- be their two dual objectives, ignoring common constants, so R_±(η)=inf_(λ≥0)(F_±(λ)+2ηλ). Fix a simple dual crossing λ_*>0, staying in a compact interval away from both endpoints. Define
```
F=(F_++F_-)/2,      g=(F_+−F_-)/2,
h=F''(λ_*), b=F'''(λ_*), d=g'(λ_*), f=g''(λ_*),
η_mid=−F'(λ_*)/2.
```
Here h is bounded away from zero, and d,f=O(1/M), with d bounded away from zero in units of 1/M. The unique nearby optimized crossing is
```
η_cross = η_mid + d f/(4h) − b d²/(12h²) + O(M^(-3)).
```
In particular, the midpoint of the two exact tilt exponents at the dual zero locates the true crossing to O(M^(-2)), improving the O(M^(-1)) scale of the two-endpoint bracket and the leading baseline limit. The stated second-order correction needs only dual derivatives at that zero, not optimization over two curves.

## Proof

Put ε=1/M. On a compact neighborhood of λ_* the differences g and all its fixed derivatives are O(ε), while the mean F converges smoothly to the strictly convex baseline. The simple undiluted difference makes d=Θ(ε) in magnitude. Both minimizers are interior near η_mid by the implicit function theorem.

At η_mid the common linear term cancels in the displacement x=λ−λ_*. The two minimized expressions, after removing the same constant, are
```
h x²/2 + b x³/6 ± (d x + f x²/2) + O(x⁴+ε|x|³).
```
Their minimizers are x_±=∓d/h+O(ε²). Substituting the leading displacement changes the minimized value by O(ε⁴), since the displacement error is O(ε²) and the objective has bounded second derivative. Therefore at η_mid the difference R_+−R_- is
```
d² f/h² − b d³/(3h³) + O(ε⁴).
```
The envelope derivative is 2(x_+−x_-)=−4d/h+O(ε²), nonzero in units of ε. On a fixed small neighborhood about η_mid this derivative is O(ε) and has the same sign, bounded away from zero in units of ε. This follows by implicit differentiation: both optimizers differ smoothly from the common limiting optimizer, and the leading difference at λ_* has nonzero derivative coefficient. Thus the zero lies O(ε²) away. On that smaller interval the derivative differs from its midpoint value by O(ε²) or less, by uniform derivative bounds, so dividing the displayed rate difference by the slope gives the claimed expansion with remainder O(ε³). For finitely many separated simple positive dual zeros the argument applies at each. It does not apply when a zero reaches saturation, or to a tangency.

## Numerical example, not used in the proof

Choose widths 1,4,16,64,256, split the signed coefficients of (z−1)(z−4)(z−8)(z−16)=[512,−736,252,−29,1] in ascending powers, and add M copies of the two-width baseline {1,4} to each side. The interior dual crossing at order 3/4 is exactly λ_*=1/2.

| M | computed η_cross−η_mid | derivative correction |
|---:|---:|---:|
| 100,000 | 6.8669569e−6 | 6.8671428e−6 |
| 300,000 | 1.1208063e−6 | 1.1208020e−6 |
| 1,000,000 | 1.2012762e−7 | 1.2012770e−7 |

For replay form probabilities p by repeating x²/(Σx²) at each width occurrence. With c=Δ−1, s=Δ+λ and q=(1+λ)/s, compute F_i=(s/ln 2)ln Σp^q. Its first derivative is (ln Σp^q+(c/s) E_q ln p)/ln 2. The second is (c²/s³) Var_q(ln p)/ln 2; the third is [c³ μ_{3,q}/s^5−3c² Var_q(ln p)/s⁴]/ln 2. Invert the first derivative by bisection for the optimizing λ on each side, then bisect in η between the two individual tilt exponents. The theorem concerns the optimized spectral rates, not wire construction.
