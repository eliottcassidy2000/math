# Sharp fastest and slowest cooling over all depths in the biased iid control

As in the [endpoint-run model](https://github.com/eliottcassidy2000/abstract-structures/blob/e89dccc8cd4bf71ee2dbe34d9f412c6646e1ca92/abstract-concepts/gilbreath-ceiling-cooling-geometric-endpoint-runs.md), let q be the chance of an endpoint and p the upper-endpoint chance conditional on an endpoint. Assume 0<q<1 and 0<p<1, p≠1/2. Put ρ=|1−2p| and h=2p(1−p). When t→∞ and n q^(t+1)→s>0, the probability of *no* ceiling has sharp asymptotic envelope

    exp(−(1−q)s/(2−q))
      ≤ subsequential limit ≤
    exp(−(1−q)s · h/[1−q(1−h)]).

The left endpoint (slowest cooling) comes from fair-packet sequences in the [carry criterion](https://github.com/eliottcassidy2000/math/blob/b2927da08532c02315f71d32360ea6080743893c/research/gilbreath-iid-cooling-binary-carry-criterion.md). The right endpoint (fastest cooling) requires eventual powers of two along any sequence converging to it. Nonpowers have a uniform gap from it at fixed p,q,s. This concerns the random-tape model only.

## Two disjoint invertible windows

Let S(t,J) be the all-zero probability of J consecutive Pascal outputs conditional on their input being an endpoint run. Let A range over binary polynomials of degree <J. The packet Fourier formula is

    S(t,J)=2^(−J) Σ_A ρ^wt((1+X)^t A).

Indeed the weight is always even for t>0 and all terms are nonnegative, giving S(t,J)≥2^(-J). For t≥J, take the first J and last J coordinates of (1+X)^t A, with the latter starting at t. Denote their vectors by L(A) and R(A). These windows are disjoint. Each map from A's J coordinates is invertible: the first is triangular with diagonal the constant coefficient 1; the last is triangular in the opposite order with diagonal the leading coefficient 1. Consequently Cauchy–Schwarz gives

    Σ_A ρ^wt((1+X)^t A)
      ≤ Σ_A ρ^wt(L(A)) ρ^wt(R(A))
      ≤ (1+ρ²)^J.

Thus S(t,J)≤(1−h)^J. At a power of two t≥J, the two windows both just copy A and nothing lies between them, so equality holds. Notice the uniform gap already for J=1: at a nonpower t, the packet has all-zero probability (1+ρ^(2^s₂(t)))/2≤(1+ρ^4)/2, versus (1+ρ²)/2 at powers.

## From a packet to the full row

For a geometrically long run the number J of available outputs has probabilities (1−q)q^(J−1). Finite J therefore control the average all-zero probability up to a geometric tail, uniformly in t. The packet bounds give extremal run-safe limits (1−q)/(2−q) and (1−q)(1−h)/[1−q(1−h)]. Along nonpowers the safe-run probability falls short of the upper limit in the limsup by at least

    (1−q)(ρ²−ρ^4)/2 > 0,

by the J=1 term; the J>t tail vanishes. Finally, the iid geometric-run renewal sandwich applies even when the run-safe probability drifts with t: along any convergent subsequence it gives exp(−(1−q)s times the limiting hot-run probability). This proves sharpness and the stated separation. It also gives a quantitative sense in which endpoint bias changes the cooling extremes without invoking any arithmetic property of prime gaps.
