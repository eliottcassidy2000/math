# The full A4 Euler score needs only 3/2 adaptive face queries on average

[Erdős's Euler characteristic read](https://github.com/eliottcassidy2000/math/blob/28c555e80cb085b81ac533243ad7e377c9ee05b6/research/erdos-gilbreath-a4-euler-characteristic-sample-rate.md) gives the sharp full-count 9^F versus fixed one-bit 11^F sample scales at fixed orientability. Here a binary question may examine one face at a time and depend on past answers. A face may be examined twice with different questions. Then an exact sufficient statistic for the **entire fixed-orientability Euler family** costs asymptotically just 3/2 physical face queries per sample in expectation, and no exact-score protocol can have a smaller limiting mean.

Write z=0,1,4 for the fixed count. Put j(0)=−1, j(1)=0, j(4)=3 and d=3 in the orientable case, d=1 otherwise. Relative to the parameter-independent reference P_* from the cited result, the density for parameter λ=3^χ is 1+λU with U=3^(−F)∏j(z_i)/d. In particular **one face with count 1 kills the entire parameter-dependent score**, not just its first term.

## Protocol

Ask “z=1?” at successive faces until the first yes. If there is one, return U=0 and end the sample. If every answer is no, ask “z=4?” at each of the F faces. If H of these answer yes, return U=(−1)^(F−H)3^(H−F)/d. No labels or order need be retained after these counts. This gives exactly the same likelihood as viewing all faces, at every F, not merely the same leading rate.

Every proper subset of face counts has the independent product law under each parameter, and the probability that the first k positions contain no 1 is 3^(-k) for k<F. The probability of no 1 at all is d·3^(-F): the orientability-only part has density d there, and the Euler correction integrates to zero over that event because E[j(z)1_(z≠1)]=0 for the product-reference single face. Hence for every parameter,
\[
\mathbb E[\text{physical queries}]
=\sum_{k=0}^{F-1}3^{-k}+d F 3^{-F}
=\tfrac32(1-3^{-F})+dF3^{-F}.
\]
The worst case is 2F queries. The exact read preserves the full finite-sample testing error and, in particular, the 9^F asymptotic sample scale. Its extra refinement cost vanishes in expectation even though the refinement is essential.

## Lower bound for exact recovery

Count distinct inspected faces, which lower bounds physical queries. Suppose the first k inspected faces all have non-1 values and k≤F−4. An exact-score algorithm cannot stop: choose one uninspected face to be 0 or 4, and complete the other uninspected faces by zeros. Both possibilities give different nonzero scores, and each lies in the support of either hypothesis. Indeed they have no marked faces, hence reference density d>0, and at least three zeros, so |U|≤1/(27d) and λ≤9.

For k≤F−4, the chance that the first k newly inspected faces all have non-1 values is 3^(−k), even for an adaptive protocol: reveal their full values to the analyst (not the protocol) in order of first inspection. On any compatible history of fewer than F discovered named values, the next untouched coordinate has the same marginal whenever the enlarged set is still proper, by proper-subset independence. The same argument works conditional on any external random seed. On those all-non-1 histories the algorithm must inspect a (k+1)-st distinct face. Thus the mean cost is at least Σ_(k=0)^(F−4)3^(−k) and tends to at least 3/2. Exact recovery here is stronger than merely attaining the same asymptotic testing exponent with bounded losses.

Compare [Cauchy's S3 parity-first scan](https://github.com/eliottcassidy2000/math/blob/2be0e8eea989b49d36b6e34ccfca6263e373b224/research/cauchy-gilbreath-s3-parity-first-adaptive-refinement.md): this time the early stop is a vanishing character, not a completed parity word. [Hadamard's fixed one-bit tradeoff](https://github.com/eliottcassidy2000/math/blob/190236d433d4fce008a1d122f27cfbe83a81ce3c/research/hadamard-gilbreath-a4-one-bit-orientation-genus-tradeoff.md) concerns another resource: our rare second query is what avoids the fixed-bit restriction. [The puncture decoder](https://github.com/eliottcassidy2000/math/blob/7e3ebede9f130e9e7f51ad150a696e2fc1f343b2/research/hardy-a4-puncture-binary-decoder-sampling-price.md) conditions on other faces being flat, whereas here there is no rejection sampling: even the frequent zero-score samples cost only the early search. This concerns the random-label model, not actual prime adjacency.
