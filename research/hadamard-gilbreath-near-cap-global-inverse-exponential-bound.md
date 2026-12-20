# Near-cap instability is globally exponential but never faster than 2^depth

[Shannon's positive Newton example](https://github.com/eliottcassidy2000/math/blob/8bb218b3c4b21f9297601d13d68c4ef773ff0ff5/research/shannon-gilbreath-near-cap-binomial-instability.md) constructs a depth-n real difference cone whose apex is M−δ and whose base includes M/2, with (M/2)/δ equal to the central Pascal coefficient at order n−1. A uniform inverse bound for completely arbitrary paths and signs is
```
max over base entries x of min(x,M−x) ≤ 2^n δ.
```
Thus the optimal worst-case constant has exponential rate exactly 2; the lower and upper bounds differ by only a factor O(√n).

**Proof.** Read the triangle from its apex toward its base, indexing a row of length j+1 by 0,…,j. Choose a path from the apex always to the larger parent. Its heights are nondecreasing toward the base because the child is the difference of two bounded nonnegative parents. Every path entry is therefore within δ of M. The index p of the marked entry either stays put or advances by one when the next longer row is exposed.

Put e(x)=dist(x,Mℤ), equal to min(x,M−x) on [0,M]. If y_i,y_(i+1) are adjacent parents and x_i=|y_(i+1)−y_i| is their child, the circle triangle inequality gives e(y_i)≤e(y_(i+1))+e(x_i), and the reverse inequality with i and i+1 switched. Use these moving away from the marked entry. In a row of length j+1 with mark p the stronger side-specific bounds are e(x_i)≤δ·2^(j−i) for i≤p and e(x_i)≤δ·2^i for i≥p, with e(x_p)≤δ. They hold at the apex. If the next mark is q∈{p,p+1}, then all old indices from i through q−1 are ≤p, and the left bound is
```
e(y_i) ≤ δ + Σ_(a=i)^(q−1) e(x_a)
       ≤ δ + δ Σ_(a=i)^j 2^(j−a) = δ·2^(j+1−i).
```
On the right the old indices from q through i−1 are ≥p; the symmetric geometric sum gives δ·2^i. This closes induction and proves the claim. The argument handles every turning pattern of the high path, without assigning any comparison signs.

This establishes the exact exponential rate of instability, rather than sharp constants at each depth. At integer fixed cap M one should not extrapolate these real-board near-cap counterexamples into surviving prime cones.
