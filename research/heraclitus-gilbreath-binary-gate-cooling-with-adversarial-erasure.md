# Binary-gate cooling remains logarithmic under adversarial coarse reads

This extends [Weil’s compressed low-toll paths](https://github.com/eliottcassidy2000/math/blob/8262c86163351af7bfc7abc423c0c9cb18c8ddb2/research/weil-gilbreath-xor-gate-low-toll-path-census-and-cooling.md). Assume that the gate lane has already become binary. In the fair reference model, its seed bits are independent fair bits. The opposing nonnegative integer lane has cap H and may be chosen adversarially, even after looking at the entire gate seed.

For a T-bit input window of a gate cone, budget k=floor(T/32). The following estimates allow the **completion of the gate bits themselves** to depend arbitrarily on the reference bits and the other lane.

* If at most floor(T/16) seed bits may be changed **at positions chosen after seeing the bits**, the probability that some completion admits a path of toll at most k is at most 17·2^(-T/4).
* If the unreliably read coordinates are **announced independently of the fair tape**, and a window contains at most floor(T/4) such sites, their values may be completed arbitrarily. The corresponding failure probability is at most 17·2^(-T/3).

Union-bound over at most N output cones; windows need not be independent. If T≥32(H−2), avoidance of those bad paths suffices to cool the whole integer lane by T double steps under the earlier rectangle bound. Each transition charges at least its gate, and every branch initiated at a later binary floor stays at most one. For a global editing rule, impose the stated edit budget in every relevant T-bit input window; a smaller global budget also suffices.

**Proof.** Let E(T,k) be the set of binary seed words for which some path pays at most k. Weil’s zero-run compression gives a bound on |E(T,k)| by summing the number of representatives with j charges:

```
sum_(0≤j≤k) 4^j [x^(T−j)] (1−x)^(-1) (1+x/(1−x)^2)^j .
```

Indeed a fixed path and specified gate word determine a unique seed word: one fresh endpoint with coefficient 1 enters at each larger interval. For coefficients of this nonnegative series, evaluate at r=15/16 to bound the coefficient by the value divided by r^(T−j). Put B=4r(1+r/(1−r)^2)=3615/4. The geometric sum gives

```
|E(T,k)| ≤ 16 B/(B−1) · r^(−T) · B^k < 17 · 2^(γT),
γ = −log₂(15/16) + log₂(3615/4)/32.
```

For arbitrary adversarial edit locations, a tape admits a bad completion only if it is in the radius-floor(T/16) Hamming neighborhood of E. Its cardinality is at most |E| times the binary ball volume, bounded by 2^(T H₂(1/16)). For fixed erased locations only 2^s different reference tapes per bad word can be in that fiber. Here γ≈0.399978; γ+H₂(1/16)<3/4, and γ+1/4<2/3. Dividing by 2^T gives the stated bounds. These are simultaneous guarantees over completions, not average guarantees for a randomized correction.

**Dependent-source form.** If an unedited gate window has point probabilities at most 2^(−hT), with no independence assumed between windows, the same cardinality argument gives 17·2^((γ+H₂(ε)−h)T) for up to εT adversarial flips, or the exponent γ+s/T−h for s coordinates fixed independently of the draw. This is a usable criterion for a specified correlated gate source; it does not give that source for primes. In particular a wheel reconstruction that is handed the raw parities already fixes the parity lane, rather than proving an entropy bound for it.

This concerns cooling *after* a verified binary seed and says nothing by itself about creating that seed or protecting the earlier leading wall on primes.
