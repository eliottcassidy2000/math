# Rare doubling has a two-term survival law in the prefix automaton

The [fair-bit prefix automaton](https://github.com/eliottcassidy2000/math/blob/e0dbc1f9b2ee605e41d9897456b0ce42cf178697/research/gilbreath-prefix-first-hit-and-bayes-pole-constants.md) subtracts one on a zero and doubles on a one, with absorption at zero. Give each independent step doubling probability p, and denote by S_p(n) the probability of never being absorbed from a positive integer n. The fair-bit survival limit in the cited work is S_(1/2)(1). The opposite, rare-doubling limit has an exact cost representation and a two-term logarithmic law.

Let W_i be independent numbers of subtractions before successive doublings, with Pr(W_i=w)=p(1−p)^w for w≥0. Then

    S_p(n) = Pr(Σ_(i≥0) 2^−i W_i ≤ n).

For fixed n≥1, as p tends to zero, with L=log(1/p),

    log S_p(n) = − L²/(2 log 2) − L log L/(log 2) + O_n(L).

In particular the mere existence of a surviving word does not approximate the probability of a surviving biased word. This is a synthetic prefix model, not a forecast for the parity of Collatz or a bound for prime gaps.

## Exact dyadic debt

After j doublings the state, if still alive, is 2^j(n−Σ_(i<j) 2^−i W_i). Absorption before the j-th doubling means the corresponding accumulated deficit reaches n. The deficits are nondecreasing and the infinite sum is finite almost surely by its finite mean. On the event it equals n, no finite partial sum can equal n except when all subsequent W_i vanish, which has probability zero. Thus the weak inequality in the formula is exact. In particular the Laplace transform of the debt is

    E exp(−u Σ 2^−i W_i) = ∏_(i≥0) p / (1−(1−p)exp(−u 2^−i)).

## Upper estimate

Use exponential Markov at u=L: Pr(debt≤n) ≤ exp(nL) E exp(−L·debt). Put c=log 2 and split the product at i≈log(u)/c and i≈(L+log u)/c. While u2^−i≥1 the denominator is bounded below by an absolute positive constant, so the log factor is at most −L+O(1). In the intermediate range p≤u2^−i<1 the denominator is ≳u2^−i, giving log factor at most −L−log u+ic+O(1). Discard the remaining factors, each at most one. The first block contributes −L log L/c+O(L), and the intermediate arithmetic progression contributes −L²/(2c)+O(L). This proves the upper estimate.

## Lower estimate

Let J=ceil(log₂(8/p)). Require for each i<J that W_i≤floor(2^i/(2J)), which spends at most 1/2 of the debt. The independent remainder has mean (1−p)2^(1−J)/p≤1/4, so it costs probability at most a factor two to keep it ≤1/2. The full debt is then at most 1≤n.

For every i<J the individual restriction has probability at least a constant times p·max(1,2^i/J). Indeed it is 1−(1−p)^(floor(2^i/(2J))+1), with the product p times that exponent uniformly bounded. Summing logarithms gives the lower bound

    −JL + Σ_(i<J) max(0,ic−log J) + O(J)
     = −L²/(2c) − L log L/c + O(L),

since J=L/c+O(1). The upper and lower bounds price the same second term. This term is missed by taking only the probability of a prescribed initial solid run of doublings, or by using only the product of probabilities to see the next doubling before a maximum-length subtraction run.

The [same-address atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/same-address-descent/archive-notes.md) suggests retaining the offset divided by the accumulated doubling rather than only that multiplier; [period versus cokernel](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/period-vs-cokernel/archive-notes.md) separates the Fair-prefix pole from the rare-success small-debt tail; [local update versus global read](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/local-update-global-read/archive-notes.md) motivates regrouping steps into geometric gaps rather than forcing an independence assumption on the visited heights.
