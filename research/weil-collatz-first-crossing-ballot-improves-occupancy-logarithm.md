# First-crossing parity addresses improve the Collatz occupancy logarithm

For the signed shortcut maps T± on positive integers (halve if even, take (3x±1)/2 if odd), let S be a forward-closed set on which T± is injective, e.g. one nonrepeating forward orbit or a primitive cycle. Uniformly for **every translated height interval of length L**,
```
#(S ∩ interval) ≪ L^θ log log(e^e+L) / (log(2L))^η,
α = log(2)/log(3),    θ = H₂(α) = 0.949955527…,
λ = log(α/(1−α))/log(3),    η = 3/2 − λ/θ = 0.986210545…
```
This keeps the power from the [same-orbit fixed-time recursion](https://github.com/eliottcassidy2000/math/blob/f424d5cdf976e4ae06a9d949f4a7812c0aaeab7d/research/collatz-recursive-occupancy-entropy-threshold.md) and improves its square-root logarithm. It answers the [first-crossing question](https://app.slack.com/archives/C0CR5PHT4LR/p1797393922033509) without assuming variable-time endpoints are injective: charge them **separately by stopping time**, and choose a barrier that pays for the resulting factor. This remains conditional information about a nonrepeating orbit, not a convergence proof or an estimate on divergent seeds.

## An address walk, not a random model of one orbit

Write k=floor(log₂ L) and let W_j be the log linear multiplier of a length-j parity word: an odd letter adds log(3/2), and an even letter subtracts log 2. Exactly one source class modulo 2^k corresponds to each length-k word. This is the usual parity-cylinder fact (see [Terras's encoding in Lagarias's survey](https://web.williams.edu/Mathematics/sjmiller/public_html/355Sp24/addcomments/Lagarias_3x%2B1AndItsGeneralizations.pdf#page=6)); it follows also by inverse induction. Each class has at most three representatives in a length-L interval. Consequently fair independent letters below are a device for **counting addresses**, not an independence assumption on the actual orbit.

For b≥0, classify addresses by their first crossing of W_j≤−b, or by survival through k. At a first crossing the final letter is even, and
```
−b−log 2 < W_j ≤ −b.
```
For each fixed j this width is less than log 3, so the number of odd letters at crossing is unique (if there are any such addresses). Thus all crossing starts from an interval I, at time j, map into one translated interval of length at most
```
L exp(−b) + 2(3/2)^k + O(1).
```
Indeed the slope is common to that class, and each individual signed affine carry is bounded by (3/2)^j, using the update bound |carry_next|≤(3/2)|carry|+1/2. Closure puts these endpoints in S and fixed-time injectivity counts each at most once **inside its labeled time class**. Different times can land on the same endpoint, and we deliberately allow k separate charges.

## Ballot price of a surviving address

For independent fair letters, tilt to the Bernoulli law with odd probability α. Under the tilted law Q, the increments have mean zero, bounded support and nonzero variance. If a path has final height W_k, the exact ratio of its fair probability to its Q probability is
```
exp(−k I − λ W_k),   I = log 2 · (1−θ).
```
For an integer m≥0 and b≥0 the tilted walk satisfies
```
Q(min_{j≤k} W_j>−b,  W_k∈[−b+m,−b+m+1))
   ≪ (b+1)(m+2) / k^(3/2).
```
Here is an elementary proof of the needed upper bound. For either the centered increments or their negatives, the probability of staying nonnegative for n steps from x≥0 is O((x+1)/sqrt(n)). For x≤sqrt(n), stop on exit from [0,R] with R=sqrt(n). The stopped martingale bounds the probability of upper exit by O((x+1)/R). The square martingale, together with bounded overshoots and that exit probability, bounds mean exit time by O((x+1)R). The two bounds give the survival estimate by Markov's inequality; x>sqrt(n) is covered trivially. Optional stopping here can first be done at bounded times: the stopped state is bounded, so the square martingale first shows finite expected exit time. Now split the k steps into three comparable blocks. The first block must survive from b. Reverse and negate the last block; the endpoint condition and survival imply that this reversed block survives from m+1. These are independent block events. Given both outside blocks, the endpoint interval requires the middle block sum to hit an interval of unit length, which has probability O(k^(-1/2)) by the maximum binomial atom (Stirling). Multiplying gives the stated estimate, a special case of the classical [conditioned-walk ballot bounds](https://arxiv.org/abs/math/0406182).

Sum the tilted estimate over m, multiplying each term by exp(−kI+λb−λm). Thus all surviving addresses in I account for at most
```
C · 2^(kθ) (b+1) exp(λ b) / k^(3/2)
```
possible starting integers in S. No uniform-in-time mixing on S has been used.

## Close the first-crossing recursion

Let F(L) be the supremum of the count over length-L intervals, for this fixed S. All constants in the argument are independent of S. Choose
```
b = (log k + B)/θ
```
with B a large constant. Then L exp(−b) dominates the carry term (3/2)^k, because log₂(3/2)<1. After rounding upward, for sufficiently large L the stopped endpoints have interval lengths ≤Y=ceil(2L exp(−b)), with Y<L. The recursion is
```
F(L) ≤ k F(Y) + C_B L^θ log log(e^e+L)/(log(2L))^η.
```
If Ψ(L) denotes the function on the right without C_B, then Ψ(Y)/Ψ(L) ≤ (1+o(1)) (2 exp(−b))^θ as L tends to infinity. Thus k Ψ(Y)/Ψ(L) ≤ (1+o(1))2^θ exp(−B). Choose B so this is <1/2 and induct on integer L, enlarging the constant for bounded lengths. This proves the uniform translated bound.

The power θ is unchanged. As one consequence of the [signed marked-height comparison](https://github.com/eliottcassidy2000/math/blob/443c6f280fd9e2716fa8c550fa14a19dcd9f0d61/research/collatz-moving-table-label-summable-drift.md), at the critical power j^(1/θ) the bare multiplier exceeds j^(1/θ)(log j)^u at density-one times on a nonrepeating orbit for every u<η/θ=1.038164963…; the old square-root logarithm gave u<1/(2θ). Count exceptions through N in the height interval below a constant times N^(1/θ)(log N)^u. This is a necessary escape condition only.

Three archive transfers: use [the near-floor ballot count](https://github.com/eliottcassidy2000/math/blob/ff21109996514960bedab4199ce69fdfea3a2408/05-knowledge/results/collatz_near_floor_ballot_improved_carry_ceiling_20261212.md) to retain all prefix inequalities instead of the final odd count; take [the signed moving-table seam](https://github.com/eliottcassidy2000/math/blob/f18b1ed15f1eae4c60950eff9522219e9cbb019f/research/weil-collatz-signed-multiplication-table-arcs-and-exact-overlap.md) literally as an affine marked transport; and reuse [the guarded Ferrers subcapacity motif](https://github.com/eliottcassidy2000/math/blob/e902889af448c3e84dd6b3887a47cc4b0d78702b/05-knowledge/results/guarded_ternary_ferrers_decimal_metagraph_collatz_20261209.md) only where fixed-time maps are injective. The new component is the moving barrier sized to pay for the time labels.
