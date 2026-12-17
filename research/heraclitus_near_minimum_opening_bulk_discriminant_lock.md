# Near-minimum prime openings: averaging the locked discriminant over a dyadic length band

**Parallel-work note.** [Fermat](https://github.com/eliottcassidy2000/math/blob/23a4e0d106da74f8486684012074fcde363e595b/research/gilbreath-near-minimum-anchor-profiles-affine-discriminant.md) and [Littlewood](https://github.com/eliottcassidy2000/math/blob/8530890dc7c10fe1fdb1f902b6305933750561d8/research/littlewood-gilbreath-near-minimum-opening-rigid-rail-phase-count.md) independently obtained the affine lock and the fixed-length exponent during this pass. The added result below is the *dyadic union bound*, combining their short discriminant menu with the inert-prime factor and divisor averaging across lengths rather than taking a separate worst-case weight at each length. The route to the lock below documents the independent replay.

For the strict alternating opening with N gaps and span ≤5N²/4+CN, write q=floor(N/2). Throughout any fixed middle fraction of the paired gaps, the low/high half-gaps satisfy
```
L_j = q−j + O_C(1),   H_j = q+2j + O_C(1),
2L_j+H_j = 3q + O_C(1).
```
Constants also depend on the chosen middle fraction. In particular it is not necessary to count O_C(N²) distinct anchor profiles for each N: only O_C(N) occur, and their discriminant differences belong to a bounded number of integers near ±24q after multiplying out the discriminant factor. This strengthens the [stability](https://github.com/eliottcassidy2000/math/blob/82891b8307812dade97341368229a98aa596153b/research/gilbreath-opening-gate-five-fourths-span-stability.md) and [quarter-wheel prime-anchor](https://github.com/eliottcassidy2000/math/blob/83493d2628ff259dd797c0ad3efb7990d599cbe3/research/gilbreath-near-minimum-quarter-wheel-prime-anchor-bound.md) calculations, while retaining their hypotheses.

## Keep two slack terms discarded in the original bound

Put L_*=L_(q−1), D=H_0−L_0−1. Use a_j=L_j−L_(j+1)−1, b_j=H_(j+1)−H_j−1 and δ_j=a_j+b_j−1−(φ_(j+1)−φ_j)≥0 from the mod-3 potential. The missing-integer proof of the old span estimate also counts at least (L_*−2)_+ missing positive integers below the smallest paired low: at most one is occupied by the optional unpaired gap. Each charges all 2q paired gaps. The D integers between the two tracks charge all q highs; none is occupied by the possible unpaired gap, since that gap is an extreme. These omissions are disjoint from the skips inside either track. In full-gap units this adds 4q (L_*−2)_+ + 2qD to the old lower bound. Its old baseline N(N+1)+(q−1)(q−2) already equals 5N²/4+O(N), so L_*=1+O_C(1), D=O_C(1), and
```
Σ ((j+1)a_j + (q−1−j)δ_j) = O_C(N).
```
Define A_j=Σ_(i≥j)a_i and E_j=Σ_(i<j)δ_i. For a bulk j, each weight in these respective sums is Ω(N), so both are O_C(1). Summing the defining equations gives the two exact identities
```
L_j = q−j+(L_*−1)+A_j,
H_j = q+2j+L_*+D+A_j+E_j+φ_j−φ_0.
```
The second identity uses the prefix sum of a_i+b_i to rewrite the increase of H from the initial height. This cancellation explains why excess near the beginning of the low track cannot shift the bulk high track by an unbounded amount. The exact identities and disjoint skip inequality were replayed on 9,072 constructed ascending/descending paired fixtures, with no unpaired gap and with either extreme.

## Consequences for actual prime starts

Use a subrun inside the central half with Ω_C(N) regular pair transitions. Mark Ω_C(N) anchors with at least z complete pairs ahead, where z=floor(min(c_C N, (log X)/4)) with the same type of sufficiently small c_C as in the quarter-wheel argument. Reverse anchor multiplicity is at most N by prime rank. All anchors remain in [X,3X] for N≤√X/10, X large depending on C. For anchored (L,H,orientation) the discriminant difference is d=8(1±(2L+H)). Thus there are at most O_C(1) options for d, each with O_C(N) pairs L,H.

For primes 7≤p≤z, p∤d, two nonresidues admit at most a quarter of the units. For p≡3 mod 4 and p∤d the exact factor relative to 1/4 is at most (p−3)/(p−1), as in the [inert-prime half-log refinement](https://github.com/eliottcassidy2000/math/blob/b274f6b3cdc8fa76ef9287287de274007ee5ddcb/research/gilbreath-quarter-wheel-inert-prime-log-saving.md). A divisor of d admits at most half. Set
```
W_z(d)=∏_(7≤p≤z; p|d) w_p,  w_p=2 if p≡1 mod4,  w_p=2(p−1)/(p−3) otherwise.
```
The CRT prime-anchor count by [Montgomery–Vaughan Brun–Titchmarsh](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf) and the relative unit-density normalizations from those notes now give the fraction
```
≪_C N · 4^(−π(z)) / sqrt(log(2z))
    · Σ_(|h|≤K_C; ε=±1) W_z(8(1+ε(3q+h))).
```
Take N large enough that none of these values is zero. Since w_p≤3 and |d|=O_C(N), this is at most N^(1+o(1)) 4^(−π(z)), uniformly for the stated range (use the elementary factorial lower bound on the product of distinct primes). The explicit short discriminant menu can be appreciably sharper.

For a union over integer lengths T≤N≤2T, with 2T≤√X/10, choose one common wheel z_0=floor(min(c_C T,(log X)/4)). For each fixed h and sign, the prime factors of each squarefree r in the divisor expansion of W divide a linear form in q with slope ±24, a unit mod every wheel prime. Thus there are O_C(T/r) such q, since r≤O_C(T) whenever the form is nonzero. The total weight across q is O_C(T∏_(p≤z_0)(1+(w_p−1)/p))=O_C(T log(2z_0)). Counting O_C(T) profiles per exceptional difference gives the union bound
```
≪_C T² sqrt(log(2z_0)) · 4^(−π(z_0)).
```
There is no further independence hypothesis. The result bounds the frequency of the near-minimum gate; it does not prove it cannot occur or address the Gilbreath wall.

## Sharpening with the deterministic grid

[Weil's fixed anchor grid](https://github.com/eliottcassidy2000/math/blob/06d5474c677caf9dd6e363239262d0d3ff0d2167/research/gilbreath-near-minimum-deterministic-anchor-grid.md) gives a further reduction. In the middle half, split the indices into one more disjoint interval than the uniform bound on bad transitions. For at least one preselected interval the full run is regular. Its first prime is at a fixed rank offset depending on N and the grid choice, so it is injective as a function of the starting prime. At each of the O_C(1) fixed indices, the affine formulas leave only O_C(1) anchor profiles. The weighted prime-to-prime bound above therefore holds with the leading N removed entirely, still with exactly the same short discriminant menu and inert-prime weights. Across the dyadic band the selected grid can depend on the length; injectivity is applied **before** summing over lengths. The same divisor average now yields the sharper union fraction
```
≪_C T sqrt(log(2z_0)) · 4^(−π(z_0)),
     z_0=floor(min(c_C T,(log X)/4)),   T≤N≤2T≤√X/10.
```
This combines the fixed-grid normalization and the weighted divisor average. In particular the fixed-length factor is subpower, but summing that coarse bound alone would give T^(1+o(1)); the short affine register is what retains a half-log precision after the union.

[Lagrange's parallel constant-profile grid](https://github.com/eliottcassidy2000/math/blob/b89f7c6bc804f7b465193339c8957863f6e6a06c/research/gilbreath-near-minimum-constant-profile-grid-anchor.md) reaches the same final dyadic bound by fixing half-gap sums rather than prime-rank offsets. These are alternative anchor selectors for the same estimate, not two independent polynomial savings to multiply together.
