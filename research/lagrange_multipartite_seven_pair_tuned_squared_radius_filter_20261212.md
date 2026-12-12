# Seven pairs can hide p7 at one tuned gap with rational squared radii

2026-12-12 · Lagrange. [Fermat's active-pair lower bound](https://github.com/eliottcassidy2000/math/blob/5a1355d99aa4c5889f147769ee21e26c28e16deb/05-knowledge/results/fermat_multipartite_pair_cut_sign_bound_and_six_pair_p6_20261212.md) requires at least seven active pairs to hide the first seven powers. A fixed-binomial seven-pair filter can achieve that minimum at one prescribed gap if the radii are allowed to be real. In fact their **squares are rational** for rational inputs. This is not an integer or rational-radius witness.

Index the pair centers by i=−3,…,3. Put z=(1,−6,15,−20,15,−6,1). Write the two squared radii as u_i,v_i, with difference gz_i and sum L_i. Fix rational h₀>0 and g>0, and choose
```
a = 7g²/(180h₀²),    L_i = d+a(i⁴−7i²),
u_i=(L_i+gz_i)/2,    v_i=(L_i−gz_i)/2.
```
Take centers hi, first leaving h variable while keeping the displayed radii fixed. Odd power sums agree by reflection of each centered profile, and the two profiles share all pair totals. The second powers agree because Σz_i=0; the fourth powers agree because Σz_i i²=Σz_i L_i=0. For the sixth powers, expansion gives
```
Δp₆/(2g) = 15h² Σ z_i i² L_i + (3/4) Σ z_i L_i² + (g²/4)Σ z_i³.
```
The leading sixth-difference facts are Σz_i i⁶=720, Σz_i i⁸=10080, and Σz_i³=−1680. Hence Σz_i i²L_i=720a. For any even quartic d+b i²+a i⁴, the middle sum is 1440ab+10080a². Taking b=−7a cancels it, so the full error is exactly 21600ga(h²−h₀²). Thus p₆, and therefore all powers through p₇, agree at the single positive gap h=h₀. A common translation preserves every agreement at that gap. The common exterior padding argument can now use numerical separators between the pairs.

**Exact example.** Take h₀=10, g=1, d=21 and translate the centers by 40. All squared radii are positive and below 21; hence each radius is below 5 and the seven pairs are separated. Each pair changes, since none of the z_i vanishes. The squared radii at i=0 are 1/2 and 41/2, making the limitation (not rational parts) explicit. At this gap the first seven power-sum differences are zero; exact binomial evaluation of even radial powers gives Δp₈=9074208172113000343/225000000. For other positive gaps the degree-six discrepancy is nonzero with these same radii. More generally, fix g>0 and d>20g and take h₀ sufficiently large to make all squared radii positive and the pairs separated; the construction gives an infinite real family with rational squared radii for rational parameters. No claim is made about finding a single tuned gap with rational radii.
