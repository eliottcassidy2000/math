# Near-minimum prime openings have only linearly many anchor profiles

The [prime-to-prime quarter-wheel bound](https://github.com/eliottcassidy2000/math/blob/83493d2628ff259dd797c0ad3efb7990d599cbe3/research/gilbreath-near-minimum-quarter-wheel-prime-anchor-bound.md) counted O_C(N²) profiles for the two bulk half-gaps. In fact the separation of the tracks constrains their combination 2L+H to an interval of **constant width**. There are O_C(N) profiles. Thus, under its assumptions, the fraction of prime starts in [X,2X] of N-gap strict openings with span at most 5N²/4+CN is
```
O_C(N · max_(|d−24 floor(N/2)|≤C′) 2^ω_z(d) · 4^(−π(z)))
  = N^(1+o(1)) O_C(4^(−π(z))),
z=floor(min(c_C N, (log X)/4)).
```
Here N is sufficiently large depending on C, N≤√X/10, and ω_z counts prime divisors in [7,z]. The saving is in the prefactor, not in the wheel's exponential base. This is unconditional for actual consecutive-prime starts, not a prime-2 wall estimate.

## Keep the two empty intervals in the slack certificate

Use the [eight-state stability ledger](https://github.com/eliottcassidy2000/math/blob/82891b8307812dade97341368229a98aa596153b/research/gilbreath-opening-gate-five-fourths-span-stability.md) with q=floor(N/2), lows L_j decreasing and highs H_j increasing; every low is below every high. Keep its internal skip charges and orientation potential φ. In the exact missing-integer count for the sum of distinct positive half-gaps, each missing integer contributes once for every gap that exceeds it. In addition to the internal skips already charged, there are two disjoint pools:

- below the last paired low L_(q−1), at least max(L_(q−1)−2,0) missing positive integers, each below all 2q paired gaps;
- between the first low L₀ and first high H₀, exactly H₀−L₀−1 missing integers, each below all q paired highs.

An unpaired last gap is an extreme, so it can occupy at most one of the lower slots and none of the central slots. In full span units the two pools add at least 4q max(L_(q−1)−2,0) and 2q(H₀−L₀−1) to the stability lower bound. The baseline from that bound is N(N+1)+(q−1)(q−2)=5N²/4+O(N). All its displayed remaining costs are nonnegative. Therefore
```
L_(q−1)=O_C(1),       H₀−L₀=O_C(1),
Σ (j+1)a_j=O_C(N),    Σ (q−1−j)δ_j=O_C(N),
```
where a_j=L_j−L_(j+1)−1 and δ_j=a_j+b_j−1−(φ_(j+1)−φ_j), with b_j=H_(j+1)−H_j−1.

## Cancellation of defects before a bulk anchor

For j in the middle third, sum the low-track recursion from j to the end. The later a costs have weights ≫N, so
```
L_j=q−1−j+O_C(1).
```
Do **not** estimate H₀ by q+O_C(1): an early missed low can cost only a small weight in the potential ledger. Instead combine the two recursions:
```
H_j = L_j + 3j + (H₀−L₀) + φ_j−φ₀ + Σ_(i<j) δ_i.
```
The early a terms cancel exactly. The earlier δ costs have weights ≫N on this range of j, and φ is bounded. Therefore H_j=q−1+2j+O_C(1) and 2L_j+H_j=3q+O_C(1). Uniformly at every bulk position, the pair differs only by bounded integers from its respective canonical tracks. There are O_C(N) possible pairs with orientation, and the discriminant difference δ=8(1±(2L_j+H_j)) has |δ|=24q+O_C(1).

Now choose the marked anchors on a long uninterrupted regular stretch in the middle third, as in the quarter-wheel proof. Each qualifying start has Ω_C(N) such anchors; a single anchor can serve at most N possible starts in prime rank. For a given profile the Brun–Titchmarsh count in reduced CRT classes from that proof bounds its normalized prime-anchor density by O(4^(−π(z))·2^ω_z(δ)). Sum over the O_C(N) profiles and the indicated constant-width discriminant interval. Finally 2^ω(d)=exp(O(log(2d)/log log(3d)))=d^o(1), since a product of k distinct primes is at least (k+1)!. This yields the stated exponent without claiming an average over the short discriminant interval.
