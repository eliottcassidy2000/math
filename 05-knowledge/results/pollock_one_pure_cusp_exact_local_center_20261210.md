# The one-pure-cube cusp has an exact five-step center constant

2026-12-10 · Lagrange

**PROVED.** In the [one-pure, three-Morse cubic sum](pollock_one_pure_three_morse_cubic_cusp_20261210.md), fix a rational critical residue box with pure coordinate zero and three simple critical roots. Let \(K\in\mathbf Z_p\) be its exact lifted critical value. At target \(K\), its exact contribution to the normalized four-variable density is
\[
 p^{-2}\left(1+\frac{p^{-3}(1-p^{-1})(1+p^{-2})}{1-p^{-5}}\right).
\]
This is independent of the coefficient of the pure cube and of the discriminant of the three quadratic directions. One such box is counted in the modulus-\(p\) normalization with weight \(p^{-3}\); its exact higher-conductor correction is the displayed term minus \(p^{-3}\). If multiple critical boxes have the same exact center, add one copy for each; boxes with different lifted centers must not be assigned this formula merely because the first digit agrees.

## Quadratic readout and the two parity streams

Lift each critical root by Hensel. In the residue box the one-variable Morse changes of coordinates preserve Haar measure: after translating to the exact critical root, a quadratic term times \(1+O(p)\) has a unique square root congruent to 1, and the resulting change of variable is bijective on the box. All four variables have a factor \(p\), so the argument relative to \(K\) becomes \(p^2(Q(v)+p c u^3)\) for a unimodular rank-three quadratic form \(Q\) and a unit \(c\). The measure of the input box is \(p^{-4}\), the density scaling \(p^2\), leaving \(p^{-2}\) times the box-normalized zero density of \(Q(v)+pcu^3\).

Let \(r=p^{-1}\), and let \(f_m\) denote the mean \(Q\)-density over Haar-uniform units times \(p^m\). At a unit target, the first-digit count is \(p^2+p\chi(-\det(Q)t)\); averaging over the target unit gives \(f_0=1\). For targets divisible by \(p\), the \(p^2-1\) regular solutions to \(Q=0\bmod p\) lift uniformly, and only the zero vector can recurse, with density weight \(r\) at \(t/p^2\). Thus
\[
 f_{2k}=1+r-r^{k+1},\qquad f_{2k+1}=(1+r)(1-r^{k+1}).
\]
For \(u\) of valuation \(\ell\), the target \(-pcu^3\) has valuation \(1+3\ell\). Its unit character is uniform because cubing preserves quadratic character and the unit of \(u\) is Haar uniform; these means therefore apply even if cubing does not permute units. Splitting \(\ell=2j\) and \(2j+1\), the average is
\[
 (1-r)\sum_{\ell\ge0}r^\ell f_{1+3\ell}
 = 1+r-\frac{(1-r)((1+r)r+r^4)}{1-r^5}
 =1+\frac{r^3(1-r)(1+r^2)}{1-r^5}.
\]
The ratio \(r^5\) comes from two cubically weighted valuation increments and three quadratic rescalings, not from a period-five recurrence in the pure complete sum. The missing \(p^{-1}\) and \(p^{-2}\) terms in the box-normalized correction are exact.

**Hostile comparison:** at targets away from the exact center the angular character need not average out, and the two parity streams do not give this value. This computation uses the cusp singularity, not a split rank-four Morse approximation.
