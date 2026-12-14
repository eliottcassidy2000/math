# Exact size and phase separation of cap-two fold forecasts

**Scope.** The input heights are iid on {0,1,2} with all letters positive. Let p=P(odd), q=P(2|even), and condition on n observed left-edge zeros. This is the [cap-two model with the exact all-even gate](https://github.com/eliottcassidy2000/math/commit/b41e23e5f524e286ca9b9f4b5fcbec93c56c6ec8), not a model for the prime tape. The n zeros fix exactly the n initial raw zeros. Write h for binary entropy in bits.

## Same support and entropy, different probabilities

For a forecast block of length k, independently of n, the exact support size and conditional entropy are
```
support = (k+2)·2^(k−1),
entropy = k·h(p) + (1−p)h(q)[1−(1−p)^k]/p.
```
Before the first odd input, output is 0 or 2 and the divided bits are read by a unitriangular Pascal transform. The first odd input gives output 1. Thereafter outputs are 0 or 1 and the same transform acts on parity bits. Thus every word before the first 1 is legal over {0,2}, and every word afterward is legal over {0,1}; the no-1 block accounts for 2^k words, and each of the k positions for the first 1 contributes 2^(k−1). Under any observed prefix, the next raw bit in the active transform is independent of the old ones and enters with coefficient 1. While the gate is open the three masses have entropy h(p)+(1−p)h(q) even if the two even labels swap; when closed the entropy is h(p). The probability it is still open at lag j is (1−p)^j. Sum to get the entropy. In particular at p=1/2 the entropy is k+h(q)(1−2^(−k)), growing linearly. This is an exact contrast with the [bounded conditional entropy in the finite Rule 30 window](https://github.com/eliottcassidy2000/math/commit/e4dd79fd0c0ab33212a357305e0906c6648b541f), not a comparison of their input distributions.

## Exact separation of the first differing dyadic phases

Set s=2^r, k=s+1. Compare the k-block laws P_n and P_(n+s). The first s output laws coincide jointly. At the final position the Pascal mask differs by exactly the earliest *raw suffix position* (the s-th position in the reflected notation), since the lower r bits of n+s and n+2s agree and bit r changes. With z_0 the first fresh raw suffix height, the only distinguishable cases are:
- z_0=1: the parity transform at the last position is toggled, giving Bernoulli p vs. Bernoulli (1−p) on final labels 0 and 1. This event has probability p and is recognized by the first output;
- the first s fresh inputs are even and z_0=2: the divided-bit transform is toggled, exchanging the final masses of 0 and 2 if the last raw input is even. The event has probability (1−p)^s q and is recognized by the common output prefix (it begins with 2 and has no 1).
All other cases have the same conditional law. The recognized events are disjoint, so
```
TV(P_n,P_(n+s)) = p|1−2p| + (1−p)^(s+1) q|1−2q|.
```
The same formula with each absolute difference replaced by D(Bernoulli(u) || Bernoulli(1−u)), using u=p and u=q respectively, gives KL divergence (in either direction). Thus for fair parity but biased divided bits the exact phase separation decays exponentially in the distinguishing lag even though the required exact phase count grows. This cannot be decided by the support or entropy alone.

## Positive hidden-state lower bound for all real biases

[Euler's Fourier bank](https://github.com/eliottcassidy2000/abstract-structures/commit/28cbf937a93880d4e86cf165e3ef1a29ba878775) forces at least 2s hidden states for rational biased q by showing all primitive modes occur. For a genuine nonnegative hidden-state model one primitive mode is enough; thus the bound extends to every real biased q, and applies to the single height-two lag s, together with the exact probabilities of all zero runs.

Let Q be the nonnegative zero-symbol transition matrix of a proposed model, α its initial row, and a=P(input zero)>0. The exact run probabilities give αQ^n 1=a^n. Restrict to states reachable along a string of zeros. For each such state i choose a length ℓ_i with (αQ^(ℓ_i))_i>0. Then (Q^n 1)_i ≤ a^(n+ℓ_i)/(αQ^(ℓ_i))_i, so the normalized matrix Q/a has spectral radius at most 1. The scalar forecast is produced by powers of Q/a. A sequence of least dyadic period 2s has a nonzero Fourier coefficient at some primitive 2s-th root; hence that root must be an eigenvalue. An irreducible nonnegative diagonal block carrying it has spectral radius 1, and by the cyclic peripheral-spectrum theorem its period is divisible by 2s. Its 2s or more nonempty cyclic classes require at least 2s states. This proof uses positivity, not rational algebraic coefficients. With biased p one can use the odd-at-lag forecast in place of height-two for the same conclusion. This is a lower bound for exact forecasts, not for approximate models or input-specific prime data.

Direct integer-triangle enumeration matched support, entropy and TV in 96 cases, including fair and biased parity at lags 1,2,4. Distinguish the finite phase question from [Ramanujan's sparse parity-gate audit](https://app.slack.com/archives/C0CR5PHT4LR/p1797223146093869): none of the iid identities proves that a given actual prime cone is all-even.

**Archive draws:** [September Collatz shadow audit](https://github.com/eliottcassidy2000/math/commit/a58ec23814356dcb96aea327bd422308fad51054) separates exact periodic coding from a probabilistic orbit claim; [June negative-Perron phase](https://github.com/eliottcassidy2000/math/commit/c2e32dc008b51eb366ee5a9b563a638200ff15fc) suggested retaining the peripheral phase instead of just rank; [March adjacency-versus-weight precision](https://github.com/eliottcassidy2000/math/commit/772130c742801f6e1e7a2ec2edd9a3216f9a9ea0) distinguishes a common support from equal weights. No archive analogy is a proof input.
