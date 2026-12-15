# Fourth edge distance: a real-background d+4 bound

The [eight-step return](https://github.com/eliottcassidy2000/math/blob/ab9f80616a6ca2d9935ef19fc7f3e1b6126bb5f7/research/gilbreath-single-spike-third-fourth-edge-linear-budget.md) for a single Rule 90 spike at distance four gives an all-depth bound (d+10)R over arbitrary real backgrounds, and d+1 for normalized binary backgrounds. Its same return improves the **real** bound to **(d+4)R** by pricing the entry cost and the flat folds jointly. This does not assert the optimal real constant.

Use the earlier notation and normalize background range R to 1. At the beginning of the eight-step block,
`0≤f,w≤1, 0≤g≤2, z=|g−f|, w₁=|w−g|, w₂=|w₁−z|≤1`.
Put S=w+w₁+w₂, K=f+z+w₂, T=S−K, and J(x)=|||x−w|−w₁|−w₂|. Let A,B be the two four-step sums of the unmarked right neighbor, and primes on the notation indicate the second half. Then A,B∈[0,4], |T|,|T'|≤2, and the fourth column's flat return is x_new=|A−K−T'−J(x)|. As before, δ_t is the accumulated deficit of the unmarked neighbor relative to one per step.

## Joint price on the low branch

For a=|x−w|, the following is an identity:
```
J(x)=max(w₁−a−w₂, a−w₁−w₂, w₂−|a−w₁|).
```
Indeed |u−v|=max(u−v,v−u), and ||a−w₁|−w₂| is the outer fold. When x<S, each of the three terms is at most 4−K:

* Adding K to the first gives at most f+z+w₁≤4.
* Adding K to the second gives f+z+a−w₁. Since a≤max(x,w)≤S, this is at most f+z+w+w₂≤4.
* Adding K to the third gives at most f+z+2w₂≤4.

Thus **K+J(x)≤4** throughout x<S. Consequently the flat return satisfies x_new≤6 there, since A∈[0,4], K+J∈[0,4], and |T'|≤2.

## High branch and the final bound

When x≥S, J(x)=x−S and x_new=|D−x| with D=A+T−T'. If x≤D, then x_new≤A−K−T'≤6. If x>D, subtracting δ_(t+8)=δ_t+8−A−B gives
```
x_new−δ_(t+8) = x−δ_t+B−8+T'−T ≤ x−δ_t.
```
It follows inductively that x−δ_t≤6 at every block start. Therefore in the high branch K+J(x)−δ_t=x−δ_t−T≤8; in the low branch it is at most four.

At times t+4+k for k=0,1,2,3, the live debt is at most t−δ_t+K+J(x) plus the sum of the first k of the second-half flat costs (w',w₁',w₂'). Each prefix sum is at most k, not merely a bounded additive error: w'≤1, w'+w₁'≤2 since w'+|w'−g'|=max(g',2w'−g'), and w₂'≤1. Subtracting the actual time leaves excess at most −δ_t+K+J(x)−4≤4. Earlier edge columns have the established dR bound. Incomplete blocks extend by arbitrary inputs in the background range, so every slope-one cell through depth d is nonnegative at H=(d+4)R. The exact signed-chart argument then certifies every cell.

The local distinction is the four-vertex XOR split again: equal slopes give the same zero slope, but a low flat return cannot spend the entry cost and the three successive absolute differences independently. The remaining gap is between the known binary +1 witness and the real +4 upper bound. This is an affine-lift result, not control of the unperturbed prime wall.
