# Exact two- and three-depth wakes for arbitrary unit-bank size

The [double-pulse theorem](https://github.com/eliottcassidy2000/math/blob/083dd73042b967b27a60e6bdd5d3900667eeb3cf/research/erdos-gilbreath-one-double-pulse-binary-bank-sharp-wake.md) gives the optimal count when the number of unit pulses is a power of two. For arbitrary bank size m, a short inverse-Pascal argument classifies exactly when the wake can have only two or three visible depths.

Take N=2^K with K≥2. Put height 2 at site zero, height 1 at m≥1 other sites, and zero elsewhere. Count live leftmost entries including depth zero. Then the minimum is:
- 2 precisely for m=N/2;
- 3 precisely for m=N/2−2^h with 0≤h≤K−2;
- at least 4 otherwise.

Indeed for binary unit bank f with first site s>0, the live count is s+wt(Zf), where Z is the binary subset transform from the cited theorem. Z is its own inverse over F₂: an interval in the Boolean lattice has an even number of elements unless it is a singleton. Also the first nonzero coordinate is unchanged by Z, since a proper submask of t is smaller than t. Thus if live count is two, s=1 and Zf is the singleton at 1, whose inverse is the upset of 1, of size N/2. If the count is three and s=2, the singleton at 2 again gives N/2. The other possibility has s=1 and Zf supported at 1 and v>1; its inverse is the symmetric difference of their upsets. Sizes are
`N/2 + 2^(K-popcount(v)) − 2·2^(K-popcount(v OR 1))`.
If v is even this is N/2; if v is odd it is N/2−2^(K-popcount(v)). Every exponent in the stated range occurs by taking an odd v>1 with the prescribed number of ones. No other possibilities remain.

On 16 sites the non-power bank sizes 7 and 6 both achieve three live depths, as does the power bank size 4. Bank size 8 attains the two-depth wake. This concerns a synthetic double pulse and arbitrary unit banks, not actual skipped-prime gaps.
