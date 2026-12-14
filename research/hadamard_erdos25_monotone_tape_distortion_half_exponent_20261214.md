# Monotone valuation events halve the sharp overlap exponent

The [unrestricted leading constant](https://github.com/eliottcassidy2000/math/commit/ee4ada0154827a4eaa4c6c73acf53e13622b341d) sees exponent k−1 for k rational anchors. If the event is increasing coordinatewise in their valuation tapes, the sharp exponent is instead **(k−1)/2**. The extremizer now asks for *at least one* positive flag, not exactly one. This is an arithmetic Haar comparison, not a #25 density defect; Ferrers error strips need not themselves be increasing.

Let P denote the shared-integer Haar law and Q the independent-anchor tape law, with independent prime blocks in each. A generic prime p has all anchors integral, distinct modulo p, and p>k. Write a=(k−1)/2. Define c_p as the largest ratio P_p(A)/Q_p(A) over increasing events of positive Q_p mass. At a generic prime,
```
c_p = (k/p)/(1−(1−1/p)^k) = 1+a/p+O_k(p^(-2)).
```
At exceptional primes these numbers are finite by the local digit-trie likelihood bounds. In particular the positive product
```
C = exp(a γ) · ∏_p c_p (1−1/p)^a
```
converges. Then the supremum of P(E) over increasing E with Q(E)≤δ satisfies
```
sup P(E) ~ C δ (log log(1/δ))^a .
```

**One block.** If the increasing event contains the zero vector it is the whole space. Otherwise let t_i≤1/p be the probability that the valuation on axis i reaches the event when other coordinates are zero (take t_i=0 if it never does). The shared law has at most one positive axis, so its probability is Σt_i. The independent probability is at least 1−∏(1−t_i). The ratio of these expressions is increasing in each t_i: with other-coordinate sum S and product R the derivative has the sign of 1−R−RS≥0. Thus setting all t_i=1/p gives c_p, achieved by the union of positive axes. Conditional sections of a global increasing event are still increasing, so replacing any finite collection of prime blocks costs at most the product of their c_p.

**Tail replacement.** For good p define θ_p=1−(1−k/p)^(1/k)=1/p+O_k(p^(-2)). Independently in each axis enlarge its probability of positive valuation from 1/p to θ_p, keeping its positive conditional distribution. This enlarged independent block stochastically dominates P_p on increasing events. To check it write q_i=p t_i. Its probability is at least 1−∏(1−θ_p q_i)≥Σ q_i/p; the inequality is multiaffine in q_i∈[0,1], and at a corner with j ones it follows from concavity in j of 1−(1−θ_p)^j and equality at j=0,k.

Take R=y=log(1/δ)·log log(1/δ), with y beyond the finite bad prime bank. Replace the blocks p≤y at cost ∏c_p; for p>y use the enlarged independent law. Its density L relative to the independent tail satisfies log E_Q L^R=O_k(1): at each independent axis the positive atom has mass 1/p, its likelihood differs from one by O_k(1/p), and the zero atom's likelihood differs by O_k(1/p²). The deviations have mean zero; Taylor expansion of (1+u)^R (with R|u| bounded) gives O_k(R²/p³) for the log moment. These sum to O_k(1). Finite-block domination extends to the countable product by stochastic coupling, and the moment bound passes by the nonnegative likelihood martingale. Hölder costs δ^(−1/R)exp(O_k(1/R))=1+o(1). Mertens gives the displayed upper constant.

**Sharpness with genuine up-sets.** On a finite exceptional bank choose local increasing events within any fixed relative error of the c_p. At every good prime through y require some positive flag. Its local likelihood ratio is exactly c_p. The Q-mass of the product cylinder has log reciprocal asymptotic to y by the prime number theorem, since good factors are k/p+O_k(p^(-2)). Choose y=(1/2)log(1/δ), leaving cylinder mass greater than δ. On a far disjoint tail use a union of positive tests in just one anchor to trim its independent mass to at most δ and within a relative o(1) of δ. This union has identical shared and independent probabilities, and can approximate an arbitrary target from below using divergent prime reciprocals with individual probabilities arbitrarily small. The resulting event is increasing. Its shared-to-independent ratio is still the full head product, which has the same leading constant as the upper bound when y is halved. Let the relative exceptional-prime errors go to zero.

So a screen written directly as a positive valuation condition pays only half the arbitrary-event log-log exponent. No such discount has been proved here for a difference of two up-sets, such as the strip left by rounding a Ferrers boundary.
