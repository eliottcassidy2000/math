# A grid of half-gap sums removes the anchor-profile factor N

The [affine-rail bound](https://github.com/eliottcassidy2000/math/blob/23a4e0d106da74f8486684012074fcde363e595b/research/gilbreath-near-minimum-anchor-profiles-affine-discriminant.md) leaves O_C(N) possible profiles for the quarter-wheel count. A different way to choose the anchor eliminates that factor. Fix C and consider N-gap strict openings of actual consecutive primes starting in [X,2X], with span ≤5N²/4+CN, as in that source. For N above a C-dependent constant and N≤√X/10, put q=floor(N/2) and z=floor(min(c_C N,log X/4)) with c_C sufficiently small. The fraction of starting primes with such an opening is at most
```
O_C(4^(−π(z)) · max_(|s|≤D_C) 2^ω_z(3q+s)).
```
Here D_C is a fixed constant, and ω_z counts distinct prime divisors in [7,z]. Thus the prefactor is N^{o(1)}, not N^{1+o(1)}. This is an upper bound for the linear-excess opening class only, not a prohibition on prime runs.

## Pick the anchor in a grid on L+H, not by ordinal rank alone

In the middle half of any qualifying opening, the [stability theorem](https://github.com/eliottcassidy2000/math/blob/82891b8307812dade97341368229a98aa596153b/research/gilbreath-opening-gate-five-fourths-span-stability.md) provides a regular stretch of at least a_C N pairs for some a_C>0. Restrict anchors to the first half of that stretch, so every anchor has at least z later complete pairs with the regular increments (−1,+2) in (L,H). The [named affine estimates](https://github.com/eliottcassidy2000/math/blob/23a4e0d106da74f8486684012074fcde363e595b/research/gilbreath-near-minimum-anchor-profiles-affine-discriminant.md) for a bulk pair at ordinal j are
```
L = q−j+O_C(1),      H = q+1+2j+O_C(1).
```
On the regular stretch, S=L+H runs through consecutive integers and R=2L+H is invariant. Also S lies in a fixed O_C(N) interval (for instance within 0≤S≤4N for large enough N) and R belongs to a constant-width interval around 3q+1. Put a deterministic grid of spacing floor(a_C N/10) on the S-axis. The eligible anchors in the stretch include a grid value of S. The grid has O_C(1) values in the allowed interval, and for each of them there are O_C(1) values of R, hence O_C(1) total profiles (L,H,orientation) because L=R−S and H=2S−R. There is no need to preserve an N-long supply of marked anchors after this selection.

For a chosen anchor prime Y at a prescribed profile, the possible starting prime ranks have the form rank(Y)−2j. The first affine estimate now forces j=q−L+O_C(1), so there are only O_C(1) eligible starts above any one such Y, rather than O(N). This is why sampling the grid does not lose its gain in reverse multiplicity. It uses actual consecutivity for the prime-rank relation. Use any one eligible grid anchor for each original start; the reverse count remains valid even if several grid points were available.

## Keep the prime-anchor normalization

For each of the constantly many profiles, both quadratic tracks are present through a full period for every odd p≤z. The [quarter-wheel and Brun–Titchmarsh calculation](https://github.com/eliottcassidy2000/math/blob/83493d2628ff259dd797c0ad3efb7990d599cbe3/research/gilbreath-near-minimum-quarter-wheel-prime-anchor-bound.md) then bounds its anchor prime count by
```
O(X/log X) · 4^(−π(z)) · 2^ω_z(δ).
```
Here δ=8(1−R) or 8(1+R) according to orientation; its odd factors are those of one of the nonzero 3q+s above. The modulus stays below X^(1/2), and the anchors are in [X,3X]. Sum over the O_C(1) profiles, apply their O_C(1) reverse multiplicity, and divide by the number of starting primes. This proves the stated result.

One can also retain the [inert-prime correction](https://github.com/eliottcassidy2000/math/blob/b274f6b3cdc8fa76ef9287287de274007ee5ddcb/research/gilbreath-quarter-wheel-inert-prime-log-saving.md) before maximizing the exceptional factor. At nonexceptional p≡3 mod4 its multiplier is θ_p=(p−3)/(p−1), while elsewhere use θ_p=1. Thus a sharper bound keeps a factor 1/√log(2z) outside and replaces the max by max_(|s|≤D_C) ∏_(7≤p≤z,p|3q+s)(2/θ_p). This uses exactly the same profiles; it does not require an average over the exceptional register.

The key distinction is that ordinal markers carry a useful inverse constraint once the first low half-gap is named. Picking one of a fixed grid of physical gap levels can replace broad anchor charging, while preserving arithmetic tests on a real prime anchor. None of this controls arbitrary prime-gap arrays or the wall at prime 2.

## Allowing the opening length to vary on a dyadic interval

For openings of any integer length T≤N≤2T, use a common cutoff z=floor(min(c_C T,log X/4)). Summing the constant-profile bound gives
```
O_C(T √log(2z) · 4^(−π(z)))
```
for the fraction of starts admitting at least one such length. The extra payoff over summing a worst-case exceptional register is obtained by the [bulk-discriminant divisor average](https://github.com/eliottcassidy2000/math/blob/4866e03d06481a686eca7fc0eb2909165791b605/research/heraclitus_near_minimum_opening_bulk_discriminant_lock.md), now with *no earlier profile factor T*. Indeed the maximum over the constant list of s is bounded by its sum. Fix a shift s. As q ranges over O(T) consecutive integers, each admissible squarefree divisor d of 3q+s restricts q to a single residue class mod d (all its primes are ≥7). When expanding the weight product, only d=O_C(T) can occur, since 3q+s is nonzero of that size. Thus the number of q is O_C(T/d), absorbing the endpoint term. The weighted average is at most O_C(T) ∏_(7≤p≤z)(1+(2/θ_p−1)/p)=O_C(T log(2z)). Multiplying by the inert-prime inverse square root proves the bound. There are at most two N for each q, which changes only the constant.

The independent [deterministic grid of prime ranks](https://github.com/eliottcassidy2000/math/blob/06d5474c677caf9dd6e363239262d0d3ff0d2167/research/gilbreath-near-minimum-deterministic-anchor-grid.md) removes the same fixed-length factor in another way: it chooses among a constant list of ordinal indices. The grid here is in the physical half-gap sum, then uses the first affine estimate to recover bounded ordinal uncertainty. Either construction combines with the divisor average for the same variable-length result.
