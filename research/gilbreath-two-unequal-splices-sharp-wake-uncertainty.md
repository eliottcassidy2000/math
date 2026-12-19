# Two unequal jump heights defeat the equal-pulse uncertainty bound

[Hadamard's marked uncertainty theorem](https://github.com/eliottcassidy2000/math/blob/9cc98c11ece1bf21429ebaf8928b19ff89392a1e/research/hadamard-gilbreath-marked-pascal-wake-uncertainty.md) gives |input support|·|wall support|≥2^K for equal-height pulses on 2^K gap sites with earliest pulse at zero. Unequal heights do not satisfy that theorem. In fact the exact two-pulse minimum can be computed for *real* positive heights.

**Theorem.** Take N=2^K≥2 sites and put positive pulses at 0 and s, with 1≤s<N, and zeros elsewhere. Among all positions s and positive heights, the minimum wall support is

    min( N/2,  2^floor(K/2) + 2^ceil(K/2) − 1 ).

For K≥4, the smaller value comes from assigning the **first pulse twice the second height** and choosing s=2^floor(K/2)−1 (or using ceil(K/2)). Thus two pulses can leave only O(sqrt(N)) hot depths. On 16 sites the pulses (height 2 at 0, height 1 at 3) give exactly seven live depths instead of the equal-height lower bound eight; those depths are 0,1,2,3,7,11,15.

## Exact scalar fold and optimization

Scale the second pulse to 1 and write a>0 for the first. All columns strictly to the right of the wall are slices of a single unit pulse and so are binary. At row t the other parent of the wall entry has value binom(t,s−1) mod 2. Thus depth t of the wall is the result of applying y↦|y−1| to a exactly c_t times, where c_t counts the 1s among these other-parent values at rows 0,…,t−1. No step with other-parent value 0 changes the wall. The parity of c_t is binom(t,s) mod 2 by the hockey-stick identity. Also c_t=0 exactly for t<s: the first one is at row s−1.

- If a is not an integer, no iterated fold is zero.
- If a is a positive integer, the first zero occurs after exactly a folds, then zero occurs every two further folds. Within each parity class of a, choosing the smallest member (1 or 2) maximizes the zero set pointwise.
- For a=1, the live depths are those with binom(t,s) even, giving N−2^(K−popcount(s)) live depths.
- For a=2, the live depths consist of all t<s and all depths with binom(t,s) odd. The sets do not overlap, giving s+2^(K−popcount(s)) live depths.

The first count is minimized at popcount(s)=1. For the second, given popcount(s)=j the earliest possible s is 2^j−1. Minimize 2^j+2^(K−j)−1 over 1≤j≤K; j as close as possible to K/2 is optimal. These counts handle all real positive amplitudes via the fold, not by a mod-2 assumption on a.

## Meaning for the missing-adjacency tests

If the original two jump heights are Ga and G with a fixed bounded perturbation of every input, the warm-versus-bounded distinction for a fixed N is exact as G→∞, by the 2^t Lipschitz bound of [the anchored Pascal wake calculation](./gilbreath-arbitrary-verified-prefix-one-break-pascal-wake.md). For equal heights the Boolean Pascal transform is enough. For unequal heights the first two units of an integral fold are decisive; treating an even leading spike as simply zero would miss the whole initial segment t<s. This is neither a realization of two prescribed prime jumps nor a counterexample to the conjecture. It identifies what the proposed marked uncertainty bound would need to retain when multiple skipped relations have different sizes.
