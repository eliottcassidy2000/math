# Noisy address feedback in interval verifiers: exact envelopes and one-cut optimization

Start from [Riemann’s noiseless simultaneous envelopes](https://github.com/eliottcassidy2000/math/blob/d3a692109162eeae497ca9edf132fac699b09bcd/research/riemann-interval-verifier-first-hit-feedback-envelope.md) and [Neményi’s address-channel distinction](https://github.com/eliottcassidy2000/math/blob/ba8c5219a06f7b5640dcf22d79c74c0689593787/research/interval-verifier-first-hit-nonuniform-address-channel.md). The finite row has W initial addresses, step width d, and at depth h survives on an interval of L_h=max(W−dh,0) for each decoded control word. Its left endpoint starts at zero and rises by an integer in [0,d] at each step. The encoder sees only the initial address; the controller sees only the transmitted label and whether survival has already ceased.

## Uniform initial address: noise clips the gain, not the shape

Pass an m-label observation through a channel which delivers the intended label with probability ρ, and with probability 1−ρ draws an independent label with an arbitrary fixed distribution on the decoder labels. Assume m≥2. At every depth the two exact envelopes are

```
upper = (1−ρ)L_h/W + ρ min(1,m L_h/W),
lower = (1−ρ)L_h/W + ρ max(0,2L_h/W−1).
```

Conditional on independent replacement, the received label is independent of the uniform address. Every prescribed surviving prefix therefore contributes exactly L_h/W, even if decoder labels differ in how often they are chosen. Conditional on delivery, the noiseless bounds apply. The same balanced bins or extremal half-split that attain the noiseless envelopes at every depth still work: the independent term is the same under *every* choice of prefix. One may not apply this argument to a nonuniform initial law without retaining the mass of the actual decoded intervals.

**Every binary-input, binary-output observation channel** has this form after relabeling: if p_0≥p_1 are the probabilities of output 0 when intended inputs are 0 and 1, the two output rows share masses p_1 at 0 and 1−p_0 at 1. The remaining probability ρ=p_0−p_1 delivers the intended label. Thus binary feedback gain scales by total variation between the two output laws, even if the two error rates differ. Degenerate ρ=1 is noiseless, and ρ=0 is independent. For a symmetric flip probability 1/4, the 14-address example with d=4 gives upper survivor masses (14,12,9,3,0)/14 and lower (14,8,3,1,0)/14.

## Arbitrary initial law: symmetric noisy binary feedback still needs only one cut

For a symmetric bit-flip channel with probability ε≤1/2, and arbitrary initial masses μ_x, the best or worst finite weighted survival objective (nonnegative depth weights λ_h) has an encoder with **one contiguous cut**, even though the optimal cut and paths can depend on the prior and objective.

For fixed decoded paths, at depth h their intervals I and J give a pointwise upper and lower envelope with mass
```
upper: ε[μ(I)+μ(J)] + (1−2ε)μ(I∪J),
lower: ε[μ(I)+μ(J)] + (1−2ε)μ(I∩J).
```
The issue is whether one initial label achieves the chosen envelope at all depths. First sort the two starts at every depth, replacing them by pointwise minimum and maximum. Both new starts have legal increments: min and max preserve the two-sided difference bounds. The intervals at each depth are unchanged as an unordered pair, so these expressions are unchanged.

For the now ordered paths, let τ_L(x), τ_R(x) be the respective lifetimes. A strict right preference cannot occur at x and a strict left preference at y>x. Otherwise choose depths h,j witnessing the two strict preferences. If h≤j, y survives in the left interval at h, while x is right-only and must lie to its right. If j<h, x survives in the right interval at j, while y is left-only and must lie to its left. Both contradict x<y. Thus all strictly left-favoring addresses precede all strictly right-favoring addresses. Put one cut between the two, assigning ties freely. It chooses the longer (or, with the labels reversed, shorter) lifetime for every address; consequently it attains the corresponding pointwise envelope at *every* depth along the selected pair of paths. Arbitrary unsorted paths cannot beat this, because their per-depth envelopes are upper/lower bounds and sorting preserves those envelopes.

This gives an exact dynamic program for any nonnegative weighted objective: at depth h the state is the two ordered starts, the local score is λ_h times the appropriate mass formula, and each start’s predecessor lies between its current value minus d and its current value. Prefix masses compute the local score in constant time. The direct transition cost is O(H W²(d+1)²); take all states outside the ordered triangle as unreachable and use horizontal then vertical sliding-window maxima/minima for O(H W²) arithmetic operations. Backtracking returns the starts and the initial cut. This is not an assertion that for arbitrary μ one policy simultaneously optimizes over *different* depth objectives.

Exact finite replay: 90 objectives across W≤6, d≤3, three integer priors and depth-price sequences, both extrema, at ε=1/4. The paired path DP agrees with exhaustive enumeration of all binary partitions and both words. The proof is independent of the replay.

Archive links: [rooted tournament comparisons](https://github.com/eliottcassidy2000/math/commit/e0aed462816c25132a6679b21765f5a0ff3c69ae) suggest preserving the cut rather than the raw labels; [local triangle-book moments](https://github.com/eliottcassidy2000/math/commit/dab525de4d3f8ecc5c18f2781279fa6858de49b9) suggest keeping both overlap and union; [the Kolmogorov-style nested deadline model](https://github.com/eliottcassidy2000/math/commit/007d2b57b7f1e3622766c14178ce6e552cddd24c) supplies the distinction between tailoring decisions to one depth and carrying a single policy through all depths. No conclusion here about actual Collatz descent or the prime wall.
