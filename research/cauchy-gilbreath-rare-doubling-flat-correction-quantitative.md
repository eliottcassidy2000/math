# A quantitative envelope for the flat rare-doubling rate correction

The [all-orders flatness theorem](https://github.com/eliottcassidy2000/math/blob/72cae9b13625d595db7589d7f10ce2ba9e4d73e8/research/gilbreath-biased-prefix-flat-rare-doubling-rate.md) gives λ(p)=1−p/2+O_N(p^N) for every fixed N. Tracking the order dependence gives a stronger uniform bound: for some absolute constant C and all sufficiently small p>0,

    |λ(p)−(1−p/2)| ≤ exp(−log²(1/p)/(2 log 2) + C log(1/p)).

This is an upper envelope, not a matching asymptotic or a sign claim. It concerns the exponential rate for eventual stopping in the synthetic prefix automaton, not the survival probability.

Use Weil's notation at the nominal root: s=−log[(1−p)/(1−p/2)] is comparable to p, j_h=2^h−1, d_k=∏ j_h, and
     
    F_nom(s)=Σ_(k≥0) (−2)^k/d_k · B_k(s),
    B_k(s)=∏_(h=1)^k j_h(1−exp(−s))/(exp(j_h s)−1).

All Taylor coefficients of this sum at zero cancel by the dyadic product argument in the flatness theorem. The new step is a Cauchy estimate *at each scale k*. For |s|≤δ·2^(−k), with any sufficiently small fixed δ>0, every factor is analytic and log of its modulus is bounded above by C₀(j_h+1)|s|. This follows by writing the factor as (1−exp(−s))/s times j_h s/(exp(j_h s)−1), whose two logarithms are analytic and vanish at zero. Since Σ_(h≤k)(j_h+1)<2^(k+1), the entire B_k is uniformly bounded on that disk, independently of k. Its Taylor coefficient of degree n is therefore at most C₁(2^k/δ)^n in absolute value.

For real s≥0 each B_k(s) is between zero and one. These two facts give a uniform order-N remainder bound, for all k and s≥0:

    |B_k(s)−Σ_(n<N) [s^n]B_k · s^n| ≤ C₂ (C₃ 2^k s)^N.

Inside half the disk, sum the Cauchy geometric tail. Outside half the disk, bound the function by one and the truncated series by a geometric majorant with an extra factor at most N; absorb N and the half-radius factor into C₃^N. The case k=0 is constant.

Use the exact cancellations to sum only remainders. Since d_k=2^(k(k+1)/2) times a product bounded below by ∏_(h≥1)(1−2^(−h))>0, completion of the square gives

    Σ_(k≥0) (2^k/d_k) 2^(kN) ≤ C₄ · 2^((N+1/2)^2/2).

Here the remaining discrete Gaussian sum is uniformly bounded over translations. Thus |F_nom(s)|≤C₅(C₃s)^N 2^((N+1/2)^2/2). Take N to be the nearest integer to log₂(1/s), and absorb linear terms into C log(1/p). As in the source theorem, the derivative in w=β/(1−y) is bounded away from zero near the first root, so the same envelope controls its displacement from the nominal value, and the change to λ is uniformly Lipschitz there. This is a quantitative refinement of all-orders cancellation using the same dyadic scales as the [lacunary first-hit series](https://github.com/eliottcassidy2000/math/blob/46b3f0aa2af5d540ebc4ce051109910d4e96db11/research/gilbreath-prefix-first-hit-lacunary-series.md).
