# All-lag bounded-order independence misses cap-three persistence

For every r≥1 there are two stationary finite-state, geometrically mixing binary tapes whose joint distribution at **any set of at most r distinct sites, at arbitrary lags**, is exactly that of fair independent bits. Yet they give opposite robust survival outcomes for the same cap-three wall. This strengthens the [interleaved-lane example](https://github.com/eliottcassidy2000/math/commit/e8a4e74e8c3484271e48ceffffa33fab21cfbac0), where the lag-r pair can detect the difference.

## Construction

Put m=r+1. Independently choose each block's length m or m+1, equally likely. Choose its parity even with probability η∈(0,1) and uniformly fill the block with that parity. Take the stationary renewal version: size-bias the origin's block length and put the origin uniformly within it. The causal finite-state chain stores position, length, and running parity. It emits independent fair bits until the last site, then chooses the last bit to make parity even with probability η. It mixes geometrically: the block boundary regenerates, the finite reachable chain communicates, and the two possible block lengths are coprime. Every finite word has positive probability.

Conditional on all boundaries, any proper subset of a block is uniform under either parity law. Every set of at most r sites is therefore jointly uniform even conditional on boundaries, since different blocks are independent and no one block is fully sampled.

## Long zero rate

Let u_k be the probability of k zeros starting at a boundary. For k≥m+1, the first block is complete; its all-zero probability at length ℓ is η·2^(1−ℓ). Thus
```
u_k = η·2^(−m) u_(k−m) + η·2^(−m−1) u_(k−m−1).
```
Let λ∈(0,1) make the sum of η·2^(−m)λ^(−m) and η·2^(−m−1)λ^(−m−1) equal to 1. Dividing the recurrence by λ^k gives a convex average, so u_k is between positive constant multiples of λ^k. Starting at an interior position given any causal past changes at most a bounded first partial block. The chance of a specified next bit is at least min(η,1−η,1/2), so the same two-sided comparison holds uniformly. Changing at most e marks changes the parity of at most e full blocks; for a fixed e the likelihood ratio is bounded above by a constant. The first partial block's conditional ratios are also bounded and the final proper subset is fair. Thus the probability of a window with at most e ones is O_e(k^e λ^k) uniformly over pasts.

At λ=1/2 the defining sum is 2η. Hence η=1/4 gives λ<1/2 and η=3/4 gives λ>1/2, though both tapes agree on all correlations of order up to r at every lag.

## Identical, strictly positive hidden transition matrices

The two models can even use *the same hidden matrix*. Sample the η=3/4 block model in both, storing the emitted bit as part of the hidden state. In the second model flip the visible bit at every last site of a block. This changes η to 1/4 without changing the chain. Now change both hidden matrices to (1−ε)P+ε·1π, where π is that common hidden chain's stationary law and 1π resets to an independent π state. The new matrix is strictly positive. Conditional on the independent reset times, the pieces are independent stationary pieces of the original tape, so arbitrary-lag r-wise independence is exactly preserved. For each emission map, the spectral radius of its zero-emission transfer matrix varies continuously with ε. At ε=0 it is the computed λ (the stationary full-support initial law sees all states), so for small positive ε the two rates still straddle 1/2. This puts the all-lag separation in the hypotheses of the [strictly positive Markov criterion](https://github.com/eliottcassidy2000/math/commit/b790bbdb0c2c3b3e7108bb322547ea06adfc2cb6), with exactly the same hidden matrix, not just the same spectral moduli.

## Separating the same capped wall

Use the [record-wall construction](https://github.com/eliottcassidy2000/math/commit/e8a4e74e8c3484271e48ceffffa33fab21cfbac0) with increments 2^k at selected increasing depths k, avoiding short intervals of length ≤e. For η=1/4 the deficiency sum converges by comparison with Σ 2^k k^e λ^k. Condition an initial prefix covering the finitely many early tests to all ones. A test crossing that prefix is safe unless it loses at most e sites to the prefix, so the conditional tail bound still holds with a fixed factor. The union bound on the resulting tail gives positive robust survival probability. For η=3/4 select floor(2^k/k) disjoint intervals from each record run of 2^k tests. Each can be all zero with conditional probability at least cλ^k, whatever the past. The probability of avoiding all these zeros is at most (1−cλ^k)^floor(2^k/k), which tends to zero. Both conclusions hold for every fixed erasure budget e.

This is a finite-state model separation, not a law of the prime gaps. In this example no collection of XORs at at most r sites, regardless of lag, sees the difference; control of growing-order deficiency statistics is a separate demand.
