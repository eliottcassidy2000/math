# Universal positive offset banks: exact orders five and six

Extend the [order-four minimum](https://github.com/eliottcassidy2000/math/blob/be29ddd2257870cc810a593c11687834ceb4ff21/research/littlewood-gilbreath-exact-minimum-universal-positive-offsets-depth-two.md). Use increasing integer offsets x_0=0. Require strictly positive signed r-th forward differences on every (r+1)-point subset for 1≤r≤R, always with coefficient +1 at the final site.

* R=5: 0,1,3,7,19,63,271,1311,… with x_j=5x_(j−1)−44 for j≥6.
* R=6: 0,1,3,7,19,63,271,1443,8475,… with x_j=6x_(j−1)−183 for j≥7.

These are coordinatewise least, with unique minimum final span at every prefix. This tightens the preselection bank for prime half-gap folds at depths three and four, not the occurrence height of actual consecutive primes.

## Exact tests

As at order four, the last negative coefficient can be moved to x_(j−1). At order five the four early coefficients are −1,+5,−10,+10. At order six they are +1,−6,+15,−20,+15. For fixed positive sites each earlier negative site is best immediately before its partner; at order six the first positive is x_0. Each paired contribution is strictly increasing as its positive index increases, so use the first four or five sites altogether. Indeed, 5x_i−x_(i−1), 10(x_i−x_(i−1)), and 15x_i−6x_(i−1) are strictly increasing by x_(i+1)≥2x_i+1. For the final order-six pair (i≥4), the increment in 15x_i−20x_(i−1) is at least 10x_i+20x_(i−1)−45x_1+15>0 by x_(i+1)≥3x_i−3x_1+1 and x_i≥8x_1+7. The necessary and sufficient new bounds are thus
```
R=5: x_j ≥ 5x_(j−1) −10x_3+10x_2−5x_1+1
R=6: x_j ≥ 6x_(j−1) −15x_4+20x_3−15x_2+6x_1+1.
```
With the displayed early sites, direct substitution at j=5,6 checks the first appearance of each new test. At j≥6 for order five (j≥7 for order six), the new test attains the displayed value and its affine lower bound dominates every lower order.

## Early increases cannot improve the tail

Let δ_i denote an arbitrary feasible offset minus the proposed one. The prefix before the new recurrence is coordinatewise least by the previous order. In both cases δ_3≥2δ_2≥4δ_1≥0. The order-three and four inequalities, tight at j=4 and j=5 respectively, give δ_4≥3δ_3−3δ_1 and δ_5≥4δ_4−6δ_2+4δ_1.

For order five put B=10δ_3−10δ_2+5δ_1. Then δ_6≥5δ_5−B≥50δ_3−20δ_2−45δ_1, and 4δ_6−B≥190δ_3−70δ_2−185δ_1≥0. The latter is strict if any δ_1,δ_2,δ_3 is positive. Since B≥0, this gives δ_6≥0 and δ_6>B/4 if an early site is increased. If only a later prefix site is increased, strictness follows directly from the positive coefficients on δ_4 and δ_5. The tail δ_j≥5δ_(j−1)−B now keeps any strict excess.

For order six put C=15δ_4−20δ_3+15δ_2−6δ_1, which is nonnegative by the lower bound on δ_4 and δ_3≥2δ_2≥4δ_1. Using order five at j=6 gives δ_7≥6δ_6−C≥105δ_4−40δ_3−135δ_2+96δ_1. Hence 5δ_7−C≥510δ_4−180δ_3−690δ_2+486δ_1≥1350δ_3−690δ_2−1044δ_1≥0. The bound is strict if any of δ_1 through δ_4 is positive, and again positivity propagates from an increased later prefix site. This proves coordinatewise minimality and uniqueness, independent of a finite truncation.

The coefficients 5 and 6 are endpoint multiplicities in Pascal's simplex, not counts of primes. The [geometric-base argument](https://github.com/eliottcassidy2000/math/blob/fb7877668478d80fb2ad16f3437b837046622fe0/research/littlewood-gilbreath-consecutive-prime-geometric-base-is-sharp.md) works at all fold depths, but the exact onset and subtractive constant proved here are specific to these orders.
