# A fixed-order product selector for height and a checkpoint Collatz address

Combine [the overlapping height decoder](kaczynski_chan_pak_unsigned_four_bin_interval_net_20261211.md) with [Euler's two-run dyadic dial](https://app.slack.com/archives/C0CR5PHT4LR/p1797009737056389). A single fixed tournament order now supports a quantitative product: an interval net of unsigned heights, and an entire binary suffix menu **inside every band of that net**. The first five parity bits depend on the height prefix and guard; the theorem does not ask them to be independent.

Let n=N−10, λ=3/4, D≥6, and
\[
 d=\left\lfloor\frac{n-2-D-2^{D-4}}2\right\rfloor\ge D.
\]
For any y in the normalized height interval [0,5664], there is a head w of length d, a two-letter guard, and a common suffix length L=n-d-2, so that the same literal +2 switch realizes every residue in *one* odd class modulo 32 as its lower count H modulo 2^D, with
\[
 |4^{-n}H-y|\le C\lambda^d
\]
uniformly over those residues. Here C is an absolute constant. Selecting mutually separated height targets in any fixed positive-length subinterval of (0,5664) gives
\[
 \Omega\!\left(\lambda^{-d}2^{D-5}\right)
\]
pairwise disjoint physical +2 pairs. Within each band all D−5 parity bits after time five are independently prescribable for H or for H+2 (choose which endpoint the continuation refers to). This does not claim simultaneous independent continuations for both endpoints.

## Length allocation and uniform error

Use the interval selector to pick w so its infinite first-visit read with a suitable continuation differs by at most the variation 3λ^d from the value with an all-B continuation. Let r vary over 2^(D−5) consecutive slots of one parity, starting at the first such r≥D, and let s=L−r. The largest r is at most D+2^(D−4), so s≥d≥D. Euler's two-letter guard ensures that for this fixed L and parity the lower count traverses every higher address over its residue modulo 32 exactly once.

For the real height estimate the inserted guard and A-run can alter a first-visit test only if a designated bin was unvisited in the head, a probability at most fλ^d for f designated bins. For the degree-four terms all nonemptiness and last-B conditions are guaranteed unless a bin misses the final B-run, of probability at most 4λ^s. Lower-degree terms contribute O(λ^n) after normalization. With the explicit unsigned bin coefficients these give an absolute bound Cλ^d, independent of the chosen higher residue. Choose target bands spaced by four times that error; different bands have integer separation greater than two once n is large. Inside one band, distinct addresses are congruent modulo 32 but differ modulo 2^D, hence their actual lower counts differ by a nonzero multiple of 32.

## Exact stopping strata after the five-step checkpoint

The parity map is a bijection on residues modulo powers of two, so prescribing an arbitrary continuation is equivalent to choosing the higher address. Let α=log_3 2, η=1−H_2(α). At a time q≤D−5 for which floor(αq)−floor(α(q−1))=1 and q exceeds a fixed constant, there are
\[
 \Theta\!\left(\lambda^{-d}2^{D-5}\,q^{-3/2}2^{-\eta q}\right)
\]
disjoint pairs **in the chosen separated band bank** for which the selected endpoint's five-step iterate first falls below that iterate after exactly q further steps. Count first-descent words from height 0 with q−1 middle steps and final step 0. Rotation after a minimum gives the lower ballot count; irrationality makes all nonempty surviving prefix heights strictly positive. For the upper bound use the same centered first/last survival and middle landing estimates as in [the sharp four-port stopping law](kaczynski_four_port_collatz_stopping_entropy_sharp_20261211.md). Both give Θ(q^(-3/2)2^(qH_2(α))) good words. The last D−5−q bits are unrestricted. The orbit starts at an exponentially large checkpoint because the height targets stay bounded away from zero; additive Collatz terms therefore never change a slope comparison at these logarithmic times.

This is a product construction for finite arithmetic data, not a proof of eventual descent for every original count, of coverage of consecutive heights, or of Chan–Pak.
