# Exact worst first-separating gap when the old histogram is fixed

Let n≥4, H≥2. For two unequal nonnegative fronts of length n and cap H with the same coordinate parity row **and** the same height histogram, maximize the least positive half-gap for which their first-cooling reads differ. The exact answer is
[
\begin{cases}
2n-2,&H=2,\\
(n-1)H-1,&H\ge3.
\end{cases}
]
The old hot mask is *not* imposed in this statement. The [without-histogram cutoff](https://github.com/eliottcassidy2000/math/blob/476eb90a6e76e21d2c03b3491f4c2309866cea47/research/gilbreath-sharp-positive-first-separating-gap-at-every-cap.md) is respectively 2n and nH−1: fixing the histogram subtracts exactly one cell's worth from the worst search.

## Upper bound

The first differing index j is at most n−2 because a single changed coordinate cannot preserve a histogram. Write P for the common prefix mass and u>v for the same-parity differing heights. If v≥3, h=P+v−1 survives the common prefix and cools just the smaller height at j. If v=2, use P+2; in either case the larger height at j does not cool. If v is cold and u≥3, use P+u−1; only the larger height reports j. For u=2 and v=0 use P+2. Since P≤(n−2)H and v≤u−2, these choices give the displayed upper bounds.

## Sharp pair

Use n−2 copies of H and the suffixes (H,c) versus (c,H), with c=H mod 2. They have common histograms, parity and maximum. A probe already cooling in the common prefix is useless. Otherwise the entering value w at the suffix is at least 2. If w≤H−2, neither suffix reports a cooling: the hot step H is too far from w, or it receives the still-smaller value w−c; the cold step never reports. If H≥3 the least potentially useful suffix entry is therefore H−1, and that value actually reports different first indices. A common prefix of at least two copies of H cannot deliver a surviving reflected output ≥H−1: every later surviving reflected fold has input ≥2, and once a fold goes below its input by reflection, all subsequent values remain at most H−2 after the next survived hot fold. Consequently attaining H−1 requires h=(n−2)H+H−1. At H=2, any surviving prefix performs pure subtraction and the first usable suffix entry is 2. These sharp fronts are attainable in positive synthetic half-gap tapes by the neighboring-sum inverse.

This is an endpoint search bound, not the size of a query bank or an assertion about chosen or consecutive prime gaps. The archive analogy is the [named first-contact boundary versus aggregate ledger](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md#discrete-geometry-and-dynamics): a fixed multiset moves the latest possible first defect one step earlier, but does not pin it.
