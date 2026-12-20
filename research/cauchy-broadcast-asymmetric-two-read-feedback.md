# Two adaptive reads already help on an asymmetric broadcast star

[Euler's symmetric three-read impossibility](https://github.com/eliottcassidy2000/math/blob/073efc6cec095ddd6f9076d6489229dadce98312/research/euler-broadcast-three-read-no-feedback.md) relies on the global sign flip. Dropping that hypothesis lowers the minimum feedback budget to **two** even on a three-leaf star with a fair root, conditionally independent edges, and every transition strictly positive. A one-read policy cannot use feedback, so the new cutoff is sharp.

## An exact positive example

For the leaves A,B,C write the pair (P(1|R=0), P(1|R=1)) in units of 1/16. Use

    A=(5,11), B=(1,9), C=(7,15).

Read A. If A=0 read B; if A=1 read C, then make the Bayes decision in each branch. The success probability is 105/128. The fixed pairs AB, AC, BC give 193/256, 193/256, and 3/4, respectively. The gap is 17/256. For the exact replay, let a_z be the probability numerator of the observed A outcome under root z. Each transcript contributes the larger of its two root-conditional likelihoods divided by 2. Equivalently success is 1/2 plus one quarter of the sum of the absolute differences of the two conditional laws. In units 1/256 those sums are 328 for the adaptive policy and 260,260,256 for the fixed pairs. Independence of the channels is the only multiplication rule.

## Exact optimization of a reflected-channel family

Let A be symmetric with accuracy s≥1/2; take B=(u,v), C=(1−v,1−u), 0≤u≤v≤1. Consider the policy reading A first and then B on 0 and C on 1. Write

    Δ=(1−s)v−su,   Ξ=(1−s)(1−u)−s(1−v).

In the positive-gap region Δ>0, the policy gains Δ over accuracy s; AB and AC gain (Δ+max(0,Ξ))/2; BC succeeds with (1+v−u)/2. To see BC, the two opposite-sign transcripts have equal likelihood under both roots, while each same-sign transcript has likelihood difference of magnitude v−u. Put t=v−u and w=v+u. The gains over AB and BC are respectively

    [t/2−(s−1/2)w − max(0,t/2+(s−1/2)(w−2))]/2,
    (s−1/2)(1−w).

Both are nonincreasing in w for fixed t. Their best value is therefore attained at u=0, where w=t. For a fixed s the gain then increases to the meeting point t=(2s−1)/s and decreases after it: before the meeting the active bound is (1−s)t/2, and after it the active bound is (s−1/2)(1−t). This gives the maximum over this family and this policy

    max_s (1−s)(2s−1)/(2s) = (3−2sqrt(2))/2,

attained at s=1/sqrt(2). It is about 8.58 percentage points. By continuity strictly positive channels approach this value. This is a reflected-family optimum, not an upper bound over all asymmetric stars or query trees.

The structural distinction is between **unequal reliability** and **unequal likelihood ratios at the two outputs**. Unequal reliability alone leaves the first answer removable by the root-flip symmetry. In the asymmetric example it tells the observer which one-sided test to use. This is also the distinction behind keeping named physical reads instead of projecting immediately to orbit counts in the [tournament endpoint collision archive](https://github.com/eliottcassidy2000/math/blob/3ab621292d7c6c36f8a5d37cda765b69db7d2688/04-computation/endpoint_collision_geometry_s95.py).

```js
const A=[5,11], B=[1,9], C=[7,15];
const step=(a,b,i)=>[0,1].reduce((S,j)=>S+Math.abs(
 (i?a[1]:16-a[1])*(j?b[1]:16-b[1])-
 (i?a[0]:16-a[0])*(j?b[0]:16-b[0])),0);
const fix=(a,b)=>step(a,b,0)+step(a,b,1);
if (String([step(A,B,0)+step(A,C,1),fix(A,B),fix(A,C),fix(B,C)]) !== "328,260,260,256") throw Error("score");
```
