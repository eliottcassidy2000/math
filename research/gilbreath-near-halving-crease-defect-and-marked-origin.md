# Near-halving fold defect and the cost of preserving an origin

[Euler's sharp midpoint example](https://github.com/eliottcassidy2000/math/blob/7bf373f5b23a572d6b334ccd63d8a70c65004b97/research/euler-gilbreath-three-height-fold-sharp-depth.md) separates diameter compression from keeping the marked origin. Exact halving is not needed: the extra fold remains forced throughout a full terminal-width band.

Fix integers d≥1 and k≥1. Begin with the full integer interval [0,N] and mark input 0. Use integer folds F_c(x)=|x−c| with c≥0. Set N=2^k d−Δ, where 0≤Δ<d. Consider sequences of k folds whose output interval is exactly [0,d].

**The marked origin can never land at zero in k folds.** Its attainable outputs are {d−Δ,d} if k=1 and every integer in [d−Δ,d] if k≥2. Consequently k+1 folds are necessary and sufficient to reach width d *and* send the marked origin to zero. This asserts a width and origin constraint; it does not prescribe every other output value.

## Exact budget and origin readout

Every fold in a k-step width-d solution must be a proper fold: if one never reduced the diameter, the remaining k−1 could not reduce N down to d, because one fold reduces a diameter by at most a factor two. The interval remains an integer interval, and when the crease c_i strictly lies in it the image starts at zero. If w_i is the width before the ith fold, w_0=N and w_k=d, then

    w_(i+1)=max(c_i,w_i−c_i),    q_i=2w_(i+1)−w_i≥0,
    Δ=Σ_(i=0)^(k−1) 2^i q_i.

Conversely any nonnegative integer q tuple with that budget comes from folds. Define widths backwards from d by w_i=2w_(i+1)−q_i; they are ≥d since every q_i≤Δ<d. At row i the allowed creases are w_(i+1) and w_(i+1)−q_i, strictly internal, with these two choices coinciding iff q_i=0. This gives exact counting of marked fold schedules by the bivariate generating function

    [z^Δ] ∏_(i=0)^(k−1) (1+Σ_(q≥1) z^(2^i q)(1+y^q)).

The exponent of y is the final deficit from d. For the proof, after the first fold the marked origin lands at its crease c_0, at deficit 0 or q_0 from the new right endpoint. At each later row let r_i denote its deficit from the current right endpoint. Since r_i≤Σ_(j<i)q_j and w_i−c_i≥d−q_i>r_i, the origin's current image is **above** the crease. Its new deficit is therefore r_i or r_i+q_i according to which crease was chosen. The choice giving a deficit for i=0 is opposite to the choice for later i, but in both cases the two options are independent. The final deficit is a sum from a chosen subset of the q_i, hence ≤Δ. This supplies the claimed coefficient interpretation and the obstruction to reaching zero.

For k=1 the only schedule defect is q_0=Δ, so only the two stated outputs occur. For k≥2, any deficit r in [0,Δ] is achievable using only q_0 and q_1. If 2r≤Δ, take q_1=r, q_0=Δ−2r and include only q_1. If 2r≥Δ, take q_1=Δ−r, q_0=2r−Δ and include both. To send the origin to zero in an additional fold, first choose the schedule with deficit zero, then fold about the right endpoint d, preserving width and reflecting the interval.

## Relation to the conditioned boundary

The exact powers of two arise because an early diameter defect shrinks by a factor two at each later midpoint; the integer origin deficit instead adds the unweighted defects that fell on the marked side. [The marked wake](./gilbreath-arbitrary-verified-prefix-one-break-pascal-wake.md) and [the finite crease-budget obstruction](./gilbreath-fold-budget-and-multilevel-boundary-obstruction.md) show other settings where endpoint or parity data do not recover the named comparison. This near-halving argument concerns free crease schedules, not a probability estimate or a bound on the available creases of the actual prime-2 wall.
