# Isolated large prime gaps have a sharp Sierpiński hot-run cap

This transfers the actual-prime [density bound for periodic drift](https://github.com/eliottcassidy2000/math/blob/93a705ea247dbba31ea85e685a97d23a7095ba71/research/littlewood-actual-prime-periodic-runs-density-transfer.md) to a nonperiodic class and uses the archive's [Pascal parity and dyadic seam](https://github.com/eliottcassidy2000/abstract-structures/commit/05dcc1f3278d32351495d0a031267399a0f89445). A mark now identifies a high half-gap on the input tape, not a residue or an average in the output. Write D(x)_i=|x_(i+1)−x_i|.

## Exact threshold support despite nonconstant background

Fix depth d≥1. Unmarked half-gaps lie in [B,B+U]. Marked gaps have the form B+H_j+η_j with 0≤η_j≤U and H_j>2E, where E=2^(d−1)U. Distinct marks are at least d+1 positions apart. Then an output is >E if and only if its depth-d input window contains a marked gap at offset k for which binom(d,k) is odd.

Proof: two tapes differing by a perturbation in [0,U] have first difference outputs differing pointwise by at most U, by | |x|−|y| |≤|x−y|; each later fold doubles this bound at most. Within one window, compare to the constant tape B with at most a single positive impulse of height H_j. The first fold cancels B. All subsequent entries are 0 or H_j, and absolute differencing on {0,H_j} is exactly XOR. Thus the unperturbed value is H_j precisely on Pascal's odd support. The error bound E, together with H_j>2E, separates the two cases. The impulse heights need not agree and no sign independence is assumed.

An impulse serves at most 2^popcount(d) output positions. More strongly, if q=d+1 is **not** a power of two, the longest consecutive hot run in this regime is at most

    2 * 2^v2(q).

Indeed the odd support consists of all submasks of d by (1+X)^d over F₂. Put s=v2(q), the number of trailing ones in d. Each contiguous block of submasks has length exactly 2^s: the lowest s digits are free and the next digit must be zero. There are at least two such blocks when q is not a power of two. Two marked windows of influence can touch but never overlap. A consecutive hot component may cross one touching seam and join a suffix block to a prefix block, but cannot cross two seams because the stencil in between has a hole. Marks exactly q apart attain the cap on synthetic tapes. At q a power of two there are no holes, and exactly q spacing can sustain arbitrarily long synthetic runs. A full hot stretch in that case forces the complete contributing mark intervals inside it to abut.

The non-dyadic cap is already sharp on actual consecutive primes. At d=4 the primes 1955333,1955381,1955389,1955399,1955407,1955417,1955467 give half-gaps (24,4,5,4,5,25). The cold band is [4,5], E=8, and the two marks are five positions apart. Fourth differences (19,19) hit the cap 2. At d=2 the consecutive primes 1109,1117,1123,1129,1151 give (4,3,3,11), hence (1,8), also hitting 2. A sieve through 2,500,000 verified the listed intervals. The threshold rule was independently replayed on 438,000 output cells of depth 1–20 with varying isolated impulse sizes and noise.

## A density bound without isolation, periodicity or signs

For a general half-gap tape from consecutive primes in [X,2X], suppose r consecutive depth-d outputs are at least H>0. Each output traces back to a top half-gap at least H, since |a−b|≤max(a,b) for nonnegative a,b. Each top half-gap can be used by at most q=d+1 output windows. Hence their supporting prime block has physical span at least

    2H ceil(r/q).

Under the isolated-band hypotheses above, for a contiguous hot block the sharper denominator 2^popcount(d) is valid if one uses the actual lower bound on the marked half-gaps instead of H.

Assume every interval of physical length h in [X,2X] has at least c h/log X primes and q≤c h/(2 log X). If the supporting prime block spans at least h, take any length-h subinterval in it. Its n primes have n−1 complete half-gaps, yielding n−q internal output windows, all still hot. Thus h≥2H(n−q)/q≥c Hh/(q log X). In particular H>q log X/c forces the whole supporting block to span less than h, and then r<qh/(2H).

Consequently if depth-d values increase by at least σ>0 each step (or decrease, by reversal), the larger half of the run gives
`r = O_c(1+ q log X/σ + sqrt(qh/σ))`.
This is an upper bound for **any** strictly drifting value sequence, not just a repeated sign pattern. For fixed d and positive integral σ it gives O_d(X^(21/80)) unconditionally, using [Baker–Harman–Pintz, §6 p. 562](https://www.cs.umd.edu/~gasarch/BLOGPAPERS/BakerHarmanPintz.pdf#page=31), and O_d(X^(1/4) sqrt(log X)) on RH, using [Grenié–Molteni–Perelli](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/BFCFB1977DDA0C3A7EAE38BCF5A9E4C8/S0025579316000310a.pdf/primes-and-prime-ideals-in-short-intervals.pdf#page=1).

If the dyadic equality-style arrangement has exact background B, one common impulse height H₀, and impulses every q positions, its complete periods all span 2(qB+H₀). With m periods in actual primes, the m+1 boundaries are an arithmetic progression: every prime ℓ≤m+1 smaller than the boundary primes must divide the common span. Under a Cramér-scale cap and fixed q the prior primorial argument then gives m≤(2+o(1))loglog X. This transfer uses the equal heights; q spacing alone is not a constant span.

**Limit:** actual primes need not present an isolated two-band window, and an arbitrary constant-residue run can stay cold or drift irregularly. The results do not give a Cramér-scale gap bound, a general run bound of logarithmic size, or control of the prime-2 apex.
