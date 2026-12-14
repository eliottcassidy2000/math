# Sublinear stochastic forecast banks at every interior divided-bit bias

**Scope.** This is the iid fair-parity cap-two fold, at a *fixed, known cut*. The encoder may assign an arbitrary mixture of common future laws to each attainable history. Accuracy means total variation at most ε for each history's entire forecast. It is not an online-update theorem, a bound for approximating the generated prime tape, or a solution to Gilbreath.

[The arbitrary-history Pascal cut](https://github.com/eliottcassidy2000/math/commit/1ab99d0cf03485bb18eaee25c9085c419e9a335f) reduces each live history to an old contribution word w, followed by independent biased XOR noise until the first future 1. [The common-information lower exponent](https://github.com/eliottcassidy2000/math/commit/e91d99070fed90dd0275ab9d8ba3d6fc50483e51) and [the sparse copy-marker upper bound](https://github.com/eliottcassidy2000/math/commit/80db04e08a3f5bc036109584bf121e0443ac5eab) price the same fixed-cut stochastic object. The construction here improves the exponent-one upper bound for **every** fixed interior q≠1/2, including q=1/4.

Set u=min(q,1−q), A=2−u/(1−u) and β=2/(3−log₂ A). Then uniformly over cuts,
```
D_q(ε) ≤ poly(log(1/ε)) · ε^(−β),
where  2/3 < β < 1.
```
At q=1/4, A=5/3 and β≈0.883769, versus the common-information lower exponent ≈0.609526. The optimal exponent remains open. Close to a fair divided bit the copy-marker construction can be better; the bounds can be minimized. At exact fairness there is a constant-size bank, a different case.

## Uniform simulation of a fixed noisy block

It is enough to treat q=u<1/2; complement output bits for q>1/2. Let a=(1−sqrt(1−2q))/2, so q=2a(1−a). For a length-j block, sample U uniformly on F₂^j. Independently produce X,Y by flipping each bit of U with probability a. Then X is uniform, and Y|X is the desired binary symmetric channel with crossover q. Let P be the joint law and W_u the conditional product law given U=u.

Choose M independent codewords U, and average their W_U to form Q. Every codeword is a product between X and Y. Thus the conditional law Q_(Y|X=x) is a mixture over M common output laws with weights given by the posterior codeword given x. The exact second moment is
```
E χ²(Q||P) = (A^j−1)/M,
A = Σ_(x,y∈{0,1}) E[W_U(x,y)^2]/P(x,y)
  = q + 2[(1−a)^4+a^4]/(1−q) = 2−q/(1−q).
```
Cross terms contribute the product expectation, and the diagonal factors coordinatewise. The unequal pairs in the one-letter sum contribute q because their probability is independent of U. The equal pairs give the stated two fourth powers. Therefore one codebook has joint TV at most (A^j/M)^(1/2)/2. Correcting the X marginal from Q_X back to uniform costs at most that joint TV again. The resulting uniform average of conditional TV errors is at most (A^j/M)^(1/2).

For target δ, choose M=ceil(4A^j/δ²). At least half of the input words then have conditional error at most δ. Translate that codebook by exclusive-OR of the same mask on both X and Y; the exact channel is unchanged and its good-input set translates. With j+1 independent uniform translates, the chance of missing any particular input is at most 2^(−j−1), so a union bound gives a fixed family that covers *every* input. The encoder chooses one good translate for its word and uses that translate's posterior mixture. Thus O((j+1)A^j δ^−2) shared output laws suffice for maximal, not merely average, conditional error. Independently, 2^j exact output laws always suffice.

## Spend the error on the observed cutoff

After a live cut the decoded old word is deterministic from the past. The all-even phase stops at a fresh J with P(J=j)=2^(−j−1), independently of that word. On this stratum approximate just the length-j biased XOR channel as above, then apply the shared forward Pascal chart, insert the first 1, and append fair noise. A codeword from one stratum is a whole future law with that stopping position. This is legal for a forecast bank: choose J with its true weights in the state mixture and then a codeword for that stratum.

Put L=ceil(log₂(2/ε)). For j<L allow δ_j=ε·2^j/L. Their weighted errors sum to at most ε/2. The tail J≥L has mass at most ε/2; assign its weight to any common fallback law. Add one law for histories whose gate already closed. Hence the total number of common laws is bounded by a polynomial in L times
```
Σ_(j<L) min(2^j, 2^[j log₂ A + 2(L−j)]).
```
The maximum exponent is at the intersection j=2L/(3−log₂ A), giving β. This uses exact output laws at the shorter strata, where precision is expensive, and simulated laws at the longer ones. The decoder never treats the old history itself as random.

## Fixed-error channel rate, and why it does not close the stopped problem

For a fixed positive block error one can refine the variance proof to rate I(U;X,Y)=1+h₂(q)−2h₂(a). Keep only the pieces of W_U with log₂(W_U/P)≤jR₀ for R₀>I. The expected deleted mass tends to zero by the law of large numbers for the product joint model; the second moment of the retained subprobability is now at most 2^(jR₀)/M. Comparing the retained average to its expectation and putting back the missing mass bounds the expected joint TV by its square-root variance plus the expected deleted mass. With M=2^(jR), R>R₀, that tends to zero, and the same translation argument gives a uniform block codebook at that rate. This is an elementary derivation for this product channel. It does **not** give the whole-forecast exponent I: the earlier stopping strata require error exponentially small in the horizon. A matching reliability function across those strata is still needed.

The one-letter second moment was independently evaluated by direct four-outcome summation at five biases, including q=1/4. [November thin-reader bounds](https://github.com/eliottcassidy2000/math/commit/41d20d7a9cff0decd23820ed7866166eb41bdf7a) prompted separating a constructive cap from a lower exponent; [October loop expansion](https://github.com/eliottcassidy2000/math/commit/23b0fdf04f898acafbf6681da68e36c4fa3046ac) is a second-moment archive analog; [July commensuration](https://github.com/eliottcassidy2000/math/commit/803b8d558ef8e6ada210987841ecdfaab766ba95) prompted using translations to replace per-input coverage by one invariant count. These are analogies, not proof dependencies.
