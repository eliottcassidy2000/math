# Rule 30: exact return clocks for all rim prefixes through horizon 64

This extends [the eight-gate rim chart](https://github.com/eliottcassidy2000/math/blob/eaf22a43007724da243d9c5d43f6de2cde97cca4/05-knowledge/results/euclid_right_rim_eight_zero_preserving_tilings_20261211.md) from the singleton to arbitrary one-sided binary data. It combines the triangular rule with a spatial transfer graph: the correct state is two consecutive *time columns*, modulo their common time origin.

## Exact transfer, arbitrary horizon

Use negative-index zeroes and the OR update
`s_i(t+1)=s_i(t) XOR (s_(i-1)(t) OR s_(i-2)(t))`.
Translate the first nonzero site to 0. For a positive integer P let a time column have P bits with cyclic indices. A prefix returns at time P iff every time column in the prefix closes; lower sites evolve independently of higher sites. If the two last columns are a,b, then the next column c must satisfy
`c(t+1) XOR c(t) = a(t) OR b(t)`.
If the right side has odd weight then the next site is the first disagreement between time P and time 0, independently of its initial bit. Otherwise there are exactly two successors (b,c), one for each initial bit. This is an exact finite graph, not a sufficient-condition heuristic. Any infinite walk lifts to an orbit returning after P, even if it was obtained by tracking only simultaneous time-rotation orbits: take a compatible representative successively at each edge. For directed paths starting at a marked state, maximum first-failure depth is finite precisely when no directed cycle is reachable. A directed cycle yields an eventually spatially periodic returning seed.

## Exact renewal and time phase

For even P the columns at sites 1,2,... are alternating *in time* until two consecutive such columns are the same. As long as they are opposite, their OR is constant one, so the next column is again alternating in time. The same is true initially because site 0 is constant one. Thus the length of this delay is read off directly from the seed: let r>=2 be the first index with s_r(0)=s_(r-1)(0), among sites 1 onward. When no such r exists the seed is one of the two spatially alternating tails and has exact time-period 2.

If r is finite, the next column has exact period 4: its cyclic derivative is alternating. For P=2 this is already the first failure (site r+1). For P a multiple of 4 the four possible pairs at sites r,r+1, determined by their initial bits, are one simultaneous time-rotation orbit. In low-bit-first integer notation the representative is a=0xA..., b=0xC..., with 4-bit digits repeated P/4 times. Conversely, each of the four representatives is reachable by choosing the phase of site 1 and the bit at site r+1. A simultaneous time rotation is a bijection of suffixes as well: on a fixed lower prefix the rim map is triangular with unit diagonal and therefore permutes each level of the binary suffix tree. The first-failure distribution is consequently phase-independent.

More generally, when (a,b) has joint minimal period d and the weight of a OR b over d positions is odd, the two successor columns have period 2d and are exchanged by rotation by d, which fixes a,b. One bit that looks like freedom at the moment a new clock is created is exactly a choice of time origin. With an even weight over d, both successors have period dividing d. This gives a period-aware reduction of the transfer graph without assuming the local gates are linear.

## Sharp horizon cutoffs

Starting at the period-four pair (sites r,r+1), let L be the maximum number of *additional* columns that can be closed at horizon P. Exact reachable-state enumeration and sink elimination give:

| P | Reachable pair states | L | Latest first failure |
|---:|---:|---:|---:|
| 4 | 1 | 0 | r+2 |
| 8 | 7 | 2 | r+4 |
| 16 | 15 | 3 | r+5 |
| 32 | 527 | 13 | r+15 |
| 64 | 42943 | 102 | r+104 |

At P=64 and r=2, one extremal prefix is `1000` followed by the following 102 bits (written with site index increasing from left to right):
`
010010000100000000001101000011000110001100100111101011000110110001100100111001000010011100001000011000
`
Its entire 106-site prefix returns, and site 106 (either initial bit) does not. The first 106 sites are indexed 0 through 105. The singleton at the same horizon disagrees already at site 15, so the singleton clock misses a sharp all-context delay by 91 sites.

Consequently up through horizon 64 the only nonzero *infinite* returning profiles, after translating the leading 1 to index 0, are the two alternating tails beyond that leading 1. This extends to all P with v_2(P)<=6: on every prefix the update is a binary triangular permutation, so all prefix orbit lengths are powers of two (adding one coordinate can at most double a period).

For independent fair initial suffix bits, r-1 is Geom(1/2) on 1,2,...; the subsequent stopping distribution does not depend on r or the activation phase. The replay gives integer counts of minimal stopping words and a Kraft total of 1 for each of the five horizons, encoding an exact receiver for when the seed first notices the passage of P steps. This does not settle the existence of infinite returning profiles of period 128 or higher. Those now have a precise structural target: create a reachable cycle after the period-four activation rather than prolonging one singleton trajectory.
