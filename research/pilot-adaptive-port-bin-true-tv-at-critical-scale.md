# Pilot-based binary questions beat fixed schedules in full TV

The [one-anchor result](https://github.com/eliottcassidy2000/abstract-structures/blob/381489884ec89c043db7bf7aab1e585f1931c7c4/marked-matching-walk/optimal-single-anchor-adaptive-score.md) gives exact finite score optimality, not TV. The [pilot score formula](https://github.com/eliottcassidy2000/math/blob/db359598395d419ca276085b3ad16ee748211f42/research/reconnection-stateful-collision-reports-and-pilot-information.md) also leaves TV open. In the symmetric critical regime, adaptivity really improves **full** TV with a nonzero fraction of full pilot reads, followed by only bits. The policy uses only reported history.

Take q equal labels, a/√q→c>0 initial urn mass per label, and k/q→1 draws. Under H all labels are iid uniform, and under R use unit reinforcement. Reveal r/q→λ∈(0,1) full pilot labels, with occupancies N_i. Then freeze a partition chosen from the pilot, and report just its bin on each of the b=k−r remaining draws. If there are o(q) bins in probability under R and
```
(1/q) sum_g (sum_{i in g}(N_i−r/q))² / |g|  → d
```
in H-probability, then the full reported transcript TV converges to
```
2 Φ( sqrt(λ²/2+(1−λ)d)/(2c) ) − 1 .
```
A deterministic uniform o(q) bound on the bin count suffices. This expression compares policies in the same critical regime; it does not claim the general optimum over arbitrary sequential policies.

## Proof: posterior shift versus residual reinforcement

The pilot likelihood from the [equal-block critical calculation](https://github.com/eliottcassidy2000/math/blob/53c470a64fad861eb1fa5226153534c1c73cd1f4/research/reconnection-critical-gaussian-tv-unequal-blocks.md) has limiting lognormal with log variance v_p=λ²/(2c²): the same martingale estimate uses k=r instead of q−2, so the variance uses binom(r,2)(q−1)/(qa)². That likelihood has mean one and hence is uniformly integrable. In particular H and R pilot laws are contiguous; order-in-probability bin bounds may be transferred from H to R.

Given the pilot, H starts the tail with iid probabilities p_g=|g|/q. R's posterior urn on the bins has total mass A=qa+r and proportions
```
p'_g = p_g + (sum_{i in g}(N_i−r/q))/A.
```
With g_count bins, the TV between this posterior Pólya tail and an iid tail with probabilities p'_g is at most O(b sqrt(g_count)/A). To see it, for a single bin with starting proportion p' its count after t draws has variance t p'(1−p')(A+t)/(A+1). The expected chi-square charge from using the predictive probabilities instead of p' is t(g_count−1)/((A+1)(A+t)). Sum the charges, use KL ≤ chi-square at each next read and Pinsker for the word. Thus under the stated bin-budget condition the posterior tail can be replaced by iid calibrated draws, at vanishing TV after averaging over the pilot. This approximation drops only residual tail reinforcement, not the shift in starting weights.

Under H the largest relative perturbation |p'_g/p_g−1| is O_P(log q/√q), uniformly over all pilot-selected bins: bound it by q/A times max_i |N_i−r/q|, and use the binomial occupancy tail and a union bound. The conditional log likelihood of the iid replacement tail is then asymptotically Gaussian with variance
```
b sum_g (p'_g−p_g)²/p_g → (1−λ)d/c².
```
Indeed the Taylor expansion of each log is its relative perturbation minus half the square; the first term is centered under H, the quadratic fluctuations vanish, and the cubic sum is bounded in conditional expectation by the maximum perturbation times the quadratic mean. A triangular-array CLT conditional on the pilot gives the result, including d=0 by the variance bound. Its mean is minus half its variance. Because the conditional limit is deterministic, this normal is independent of the limiting pilot log likelihood: condition a bounded joint characteristic function on the pilot. The modified joint likelihood again has mean one, so the TV tends to the Gaussian affinity formula for the sum of the variances. This gives the assertion for the actual experiment too.

## Exact consequences for counting and for a single bit

* **Group by pilot count.** This keeps each N_i separate only up to its value, with at most O(√q) bins since distinct nonnegative counts summing to r require a triangular number of pilots. The multinomial occupancy average q^(-1) sum (N_i−r/q)²→λ (by bounded moments and the joint Poisson limit of two occupancies). Hence d=λ and this protocol retains exactly 2λ−λ² of the full critical **log-variance**, and the corresponding full TV. This is the same fraction previously known for the score, now for the limiting experiment.
* **One bit per tail draw.** Ask whether its label appeared at least t times in the pilot, with fixed integer t≥1. Write X∼Poisson(λ), p_t=Pr(X≥t), and y_t=λ Pr(X=t−1). Then d=y_t²/[p_t(1−p_t)]. These constants follow from the joint Poisson occupancy limit and the identity E[(X−λ)1_{X≥t}]=λ Pr(X=t−1). For any chosen pilot realization, an optimal two-bin cut for the variance is a threshold on N_i: the loss is within-bin squared deviation of the scalar N_i−r/q, and assigning each label to its nearest of two current centroids cannot increase it. This is an exact optimization of the conditional shift component; no optimum over fully adaptive tail policies is asserted.
* **Fixed-schedule comparison.** Any predetermined binary channels after the same full pilot have no order-one tail contribution at this scale. The pair budget in the [full rotating-channel theorem](https://github.com/eliottcassidy2000/math/blob/289812f81255f748f70b60c6ad2a510e648dccc3/research/noisy-reconnection-full-gaussian-tv-arbitrary-channel.md) is at most binom(r,2)(q−1)+O(q²), since every pair involving at least one rank-one centered channel contributes at most one. Its limiting TV only uses v_p. At λ=1/2 and t=1 the adaptive one-bit tail gives total variance numerator about 0.318 (in units c^(−2)), versus 0.125 for the best fixed schedule. The improvement comes from the pilot-dependent proportion shift, not more marginal bits or hidden access to tail labels.

Three archive comparisons from the original pilot crosswalk: [Paley occupancy without identifying the roots](https://github.com/eliottcassidy2000/math/blob/28d8309dff633b0eff5e4282d7f0e49fbf17909f/05-knowledge/results/paley_line_probe_critical_window_poisson_20261211.md), [the shared Zeckendorf mediator](https://github.com/eliottcassidy2000/math/blob/bf43e53e41a80db15bc8dc49950ab2098aaefad5/07-reflections/zeckendorf-non-consecutivity-pairing.md), and [chessboard ring profiles](https://github.com/eliottcassidy2000/math/blob/6df5f0c1b267d97d59209f77555b5484d7a32172/04-computation/experiments/chessboard_weave_20261006_census.out). None supplies the actual urn process on prime data.
