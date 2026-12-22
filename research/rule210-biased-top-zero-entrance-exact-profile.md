# Rule210 with a biased highest stream: exact zero-entrance profile

22 December 2026. Complements [Euler's adaptively biased common-top wall bound](https://app.slack.com/archives/C0CR5PHT4LR/p1797947099031709) and generalizes the [fair zero-entrance formula](https://github.com/eliottcassidy2000/math/blob/987ddc8812c4a682320ccf29570bc069ac7d7b4c/research/rule210-zero-start-exact-depth-uniform-tv-profile.md). Everything below is about the **highest emitted prefix**, iid Bernoulli p with 0<p<1, and direct rows below it. The reference is the bi-infinite iid Bernoulli-p highest row with the same direct map. This is NOT a stationary law of a raw-drive biased inverse stack. In fact for p≠1/2 the direct row need not preserve the input distribution.

Put α=p/(1+p). The total-variation distance between the two infinite vertical pairs at time t, with the cold entrance giving boundary 00 in every direct row, is
```
t=2m≥2:      α[(1+2p)p^(m−1)−p^(2m−1)],
t=2m+1≥1:    α[3p^m−p^(2m)],
t=0:         1−(1−p)²/(1+p).
```
It is the exact supremum of the distances for all finite stack depths.

The frozen token parser is deterministic, so it does not require the bits to be fair. The active-marker probability, starting with m_0=0, is u_j=α(1−(−p)^j), because u_j=p(1−u_(j−1)). The equilibrium horizontal marker has probability α. At a follower position q, a length-l Pascal chain starts at j=q−2l+1, and its cold subprobability is a_j p^(l−1) for j≥1 and zero otherwise. Here a_1=p, while a_j=p(1−p)(1−u_(j−2)) for j≥2. The reference subprobability is α(1−p)p^(l−1). Conditional on the length and the type, the follower bits are independent Bernoulli p in both laws and the other bit is either deterministically 1 or a common Bernoulli-p constant. Infinite traces distinguish these types and lengths. The neither-follower type contributes absolute mass difference (1−p)|u_(t−2)−α| for t≥2. The sum of follower absolute mass differences is 4αp^v−αp^(2v−1) for column q=2v≥2, and 2αp^v−αp^(2v) for q=2v+1. These follow by summing the interior geometric deviations, the special j=1 weight when present, and the missing tail. Combining these at q=t−1,t and halving proves the formulas. At t=1 only the neither-follower type occurs in the cold law; at t=0 its pair is deterministically zero. As finite vertical windows exhaust the profile, their TV distances increase to the full-profile distance.

There is also a precise bias effect on Hardy's [fair vertical sign-correlation law](https://app.slack.com/archives/C0CR5PHT4LR/p1797946791743109). Write μ=2p−1. Conditional on follower length l, the sign product between vertical levels zero and h has expectation
```
(−1)^binom(h,l) · μ^[number of i=1,…,l−1 with binom(h,i) odd].
```
This is the pinned Pascal coefficient and the remaining independent complemented Bernoulli bits. It gives disagreement (1−p)p^q for h=q a power of two, reducing to the fair result at p=1/2. But for h=1 versus 3 the difference of the sign correlations (lag 3 minus lag 1) is α·pμ·(1+pμ)·(pμ+p−2), nonzero at every p≠1/2. Equal valuation of the lags is therefore insufficient under bias. These are comparisons with vertical level zero in the canonical reference, not a claim of vertical stationarity or of a spectral measure under bias.

Three further archive links: [joint Markov cooling and order reversal](https://github.com/eliottcassidy2000/math/blob/66eac1c3580a720ef19b29cd9fc9b8f8fede689c/research/hadamard-gilbreath-joint-markov-cooling-order-reversal.md) separates an initialized law from a common marginal; [positive-offset Markov washout](https://github.com/eliottcassidy2000/math/blob/66eac1c3580a720ef19b29cd9fc9b8f8fede689c/research/euler-gilbreath-markov-positive-offset-washout.md) keeps the actual unmatched entrance term; [Rule30 right-guard Fibonacci monoid](https://github.com/eliottcassidy2000/math/blob/66eac1c3580a720ef19b29cd9fc9b8f8fede689c/research/rule30-one-step-right-guards-fibonacci-monoid.md) contrasts a finite guard from an exact renewal parser. Here the bias acts through the actual follower geometric law and can break an exact fair parity-class equality.
