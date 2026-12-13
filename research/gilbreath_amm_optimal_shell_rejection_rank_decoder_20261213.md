# Optimal exchangeable rejection from a Gilbreath interval apex

Start from the [single-transposition construction](https://github.com/eliottcassidy2000/math/commit/4bbddb29d6fe047cc24544539b10b545ed1e32a5) and the [ordered cut-path atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/3c339a07f5077d0805ba841336bb4e11ed93fc5a). This is a distinct finite-block rejection model: observe one block of n exchangeable marks, accept or reject, and if accepted return the *given* apex statistic H. It is not the fixed deadline in AMM 12592 and does not assert that prime inputs are exchangeable.

## Exact optimum simultaneously at all biases

Let N_(w,b) count words of weight w with H=b. An accepting set gives an unbiased output under every common independent coin bias θ∈(0,1) iff it accepts equally many 0- and 1-output words in each Hamming shell. Necessity follows by dividing its signed acceptance probability by (1−θ)^n and reading coefficients of the resulting polynomial in θ/(1−θ). Sufficiency holds under any exchangeable law, since words of a given weight are equiprobable.

For each shell pair the i-th H=0 word and the i-th H=1 word in their chosen ordered lists, stopping at the smaller list. Accept exactly the paired words. This single deterministic rule is optimal simultaneously for every θ and every exchangeable law:
```
P_accept(θ) = 2 Σ_w min(N_(w,0),N_(w,1)) θ^w(1−θ)^(n−w)
            = 1 − Σ_w |N_(w,0)−N_(w,1)| θ^w(1−θ)^(n−w).
```
No invariant coin-bias assumption is hidden in the chosen order. The pairing operation preserves the shell, not necessarily an adjacent transposition. It also shows rejection is unavoidable for an all-bias rule returning H on all tests: in shell zero the only word has a deterministic apex.

## Execute the pairing middle-out without enumerating words

For an interval-polynomial apex, let W(i,j) be the XOR of interval coefficients for intervals lying strictly between successive zeros i<j (allow sentinel zeros). A zero-cut path accumulates weight j−i−1 and apex parity W(i,j) at each jump, plus any fixed constant at the end. Count paths by last cut, remaining weight and parity, using O(n³) integer operations, or use the reverse recurrence. If the apex is instead a single-length band, keep only the current run length capped at that length, current weight and parity. Whenever the new mark closes a selected length-a interval of ones, flip parity. This costs O(n²a) integer operations, with exact counts.

Forward and backward versions give conditional counts for an arbitrary forced prefix and suffix. Read a word in any fixed position order, including alternating inward or outward from the middle, and use these counts with already read positions clamped to determine its rank among words of its weight and apex value. Equivalently recompute the DP at most n times. At each 1 in the chosen lexicographic order, add the size of the branch with 0 that still meets the target weight and apex. Accept by comparing that rank with the opposite-apex shell count. Running the rankings backward also constructs the mate. This is an explicit reversible pairing on the accepted set, not a promise that a few marked coordinates determine an arbitrary word.

## A regime where one swap is far from optimal

For the disjoint equal-block band H= XOR of b disjoint ANDs of length a≥2, the signed shell-generating polynomial is D(z)=((1+z)^a−2z^a)^b. At any fixed 0<θ<1, the optimal acceptance tends to one exponentially as b increases, including the Lucas tiling subsequence a fixed power of two and b a power of two. For each pair of blocks, the shell of weight a contains two H=1 words (choose which block is full), and binom(2a,a)−2≥2 H=0 words. Hence the two-block signed coefficient norm weighted by θ^w(1−θ)^(2a−w) is at most 1−4θ^a(1−θ)^a. The weighted absolute coefficient norm is submultiplicative under polynomial multiplication with additive block sizes; group into floor(b/2) pairs to obtain
```
P_accept ≥ 1−(1−4θ^a(1−θ)^a)^floor(b/2).
```
By contrast a single coordinate transposition in this family accepts with probability at most the probability its two bits differ, at most 1/2 and often less. At the two symmetric exceptions (full AND or full-array XOR), H depends only on weight and the optimum is exactly zero.

This is a precise universal fairness and rejection theorem conditional on the model. No conclusion about the actual primes entering cap three follows.
