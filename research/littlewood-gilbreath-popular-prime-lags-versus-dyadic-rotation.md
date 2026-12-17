# Actual prime words recur at many lags, but density does not select a dyadic lag

The [near-dyadic three-window reduction](https://github.com/eliottcassidy2000/math/blob/ece2ab87e5c8c19721a34583c1f7ddc39d84e0f6/research/littlewood-gilbreath-near-dyadic-three-window-rank-and-triangle-board.md) reduces the disjoint-boundary zero test to two homogeneous words at a named prime-index lag. The finite shift control preserves the observed word histograms. Here is an infinite arithmetic consequence of averaging ordinary lags, and a rotation example showing its precise limit.

## Many popular lags of actual prime words

For fixed m≥1 let A be the start indices of all-1-mod-4 words of length m among the first N odd primes (fully contained words). Then |A|≥δ_m N for large N, for some δ_m>0, by [Maynard, Theorem 3.3](https://arxiv.org/html/1405.2593#S3.Thmtheorem3.3). Use a block of at least two primes if m=1. The loss of at most m−1 starts at the right endpoint is harmless.

For any A⊆[1,N] write C(d)=# {i : i,i+d∈A}. Zero pad outside [1,N]. The sum of squared counts in the N+L−1 length-L moving windows is exactly L|A|+2Σ_(1≤d<L)(L−d)C(d): each ordered pair at distance d is in L−d windows. The sum of the window counts is L|A|. Hence
```
Σ_(1≤d<L) (L−d) C(d) ≥ (L²|A|²/(N+L−1) − L|A|)/2.
```
Suppose |A|≥δN, 4/δ≤L≤N. Then L|A|≥4N; replacing N+L−1 by 2N and paying the diagonal gives the lower bound δ²NL²/8. Since L−d≤L, Σ_(1≤d<L) C(d) ≥δ²NL/8. Each C(d)≤N; thus at least δ²L/16 distinct lags d<L satisfy C(d)≥δ²N/16. Even after discarding d<δ²L/32, at least δ²L/32 remain. This is an actual-prime result for every growing lag budget L≤N and fixed m. It asserts nothing for a selected lacunary sequence of lags.

At short *named* lags independent of this averaging, Maynard gives a different bound: a single contiguous all-1-mod-4 word of length P+m forces the two words of length m to start P apart. Consequently for fixed P the matches also have positive lower density. The archive's [dense short monochromatic panels](https://github.com/eliottcassidy2000/math/blob/2985556ed09a1459cb9804fc0a87ab7f22de895b/research/gilbreath_sublogarithmic_monochromatic_prime_panel_span_20261215.md) go further in physical span and growing modulus. Their use of contiguous panels, which pay for the whole gap, differs from the ordinary-lag argument above, which uses only length m even for macroscopic lag budgets.

## A single synthetic tape avoids every power-of-two lag

Choose a base-four irrational α whose digits are all 1 or 2, for example digit 2 precisely at square positions and 1 elsewhere. The unbounded gaps between 2s exclude eventual periodicity. In binary each base-four digit is 01 or 10. The resulting binary expansion has no 000 or 111, so every binary suffix, including the suffix after any shift s≥0, represents a number in [1/8,7/8]. Thus ||2^s α||≥1/8 for *every* s.

Fix m. Choose 0<η<min(1/8,min_(1≤j≤m)||jα||). Mark A={n≥0 : {nα}∈[0,η)}. Distinct marks cannot be separated by 1,…,m, or by any power of two: a same-interval pair would force the corresponding rotation difference to have circle distance <η. Rotation equidistribution gives density η in every fixed index residue progression, measured relative to that progression (use the geometric sum for the irrational step qα). Now fill a synthetic binary tape with a zero word of length m beginning at each mark, and ones everywhere else. The separating gaps ensure that the zero-word starts are exactly the marks. Every fixed local word is a finite Boolean combination of translates of the interval membership condition, hence a finite union of intervals up to endpoints. Its frequency likewise exists and does not depend on the fixed index progression sampled. Those frequencies need not be the fair-bit frequencies.

This single tape has a positive density of width-m zero words and all the above local histogram regularity, yet no pair of them occurs at any dyadic lag. In particular with m=w+h, w≥2h, it simultaneously suppresses the three-window event at every depth P+h with P≥m. This is distinct from [the opposite fixed-depth tapes with fixed value-progression counts and small gaps](https://github.com/eliottcassidy2000/math/blob/99d34f42d2bd7013ac2ce4efb6b39725735f1baf/research/weil-gilbreath-dyadic-parity-fixed-progression-counts-small-gaps.md) and from [homometric tapes with the same joint word histograms at all lags](https://github.com/eliottcassidy2000/math/blob/8995dd69c3f3326925ceb7fcc0c404323dfd23ff/research/gilbreath-homometric-word-pairs-hide-independent-mersenne-gap-bits.md). The construction makes no claim about prime values, their gap cap, or a counterexample to Gilbreath.

The gap in the proof strategy is therefore concrete: the actual fixed-width prime-word density controls a wide ordinary-lag average, but cannot be restricted to powers of two using local frequencies or equidistribution in fixed index progressions alone.
