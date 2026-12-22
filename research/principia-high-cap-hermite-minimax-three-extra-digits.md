# The three-extra-digit Hermite minimax constant

For the [fixed-extra-degree high-cap law](https://github.com/eliottcassidy2000/math/blob/f7ecc1b12709bf862f3344dd2dffbb97f75d8ad2/research/shannon-principia-high-cap-fixed-extra-degree-hermite-minimax.md), the third constant M_3 is approximately **0.6425385836**. The optimal monic cubic is x³−a x with a approximately 1.6403657936. An exact one-variable characterization follows.

Odd symmetrization of any monic cubic does not increase its Gaussian-weighted sup norm, so it suffices to minimize over x³−a x. For a≤0 the weighted norm is at least that of x³. For a>0 put t=x², and let u,v be the two positive roots of t²−(a+3)t+a=0, with u<1<v. These are the two nonzero extremal locations obtained by differentiating e^(−x²/2)(x³−ax). Here v=(3−u)/(1−u), a=uv. The inward and outward magnitudes are
```
I(a)=u^(3/2)(v−1)e^(−u/2),
O(a)=v^(3/2)(1−u)e^(−v/2).
```
The inward peak is strictly increasing with a: on 0<x<sqrt(a) each positive magnitude x(a−x²)e^(−x²/2) increases, and the interval expands. The outward peak is strictly decreasing: on x>sqrt(a) the positive magnitude x(x²−a)e^(−x²/2) decreases and the interval shrinks, with the maximum achieved in the interior. As a goes from zero to infinity the inward peak goes from zero to infinity, and the outward peak goes from a positive value to zero (use the Gaussian tail of x³). Therefore the unique minimizer in the odd family is the unique equality I=O. Equivalently solve
```
(3/2) ln(u/v) + ln((v−1)/(1−u)) + (v−u)/2 = 0,  v=(3−u)/(1−u).
```
The root is u≈0.3855297287 and v≈4.2548360649. This characterization is exact; the numerical values just evaluate it. The corresponding cap ratio for three extra digits is asymptotic to M_3 [2/((1+64/81)√r)]³ by the linked fixed-degree result.

Three archive guides: the [trefoil Pell carry](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/trefoil_3_to_1_pell_carry_and_moore_56_chart_20261209.md) suggests retaining the two marked branches rather than averaging them; the [Zeckendorf–Ferrers cube packing](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/tournament_cube_zeckendorf_ferrers_packing_20261209.md) suggests applying an involution before optimization (here odd symmetrization); [Pollock window extrema](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/shannon_pollock_haar_sharp_tail_and_window_extremes_20261210.md) suggest pricing each window on its own before balancing the two peaks. No pinned-phase claim is made.
