# Rigid fold windows attain the wheel envelope to all logarithmic orders

The [free-packet envelope](https://github.com/eliottcassidy2000/math/blob/0171e4e861fa196d05e4e360a376e4f705afd00d/research/weil-gilbreath-rank-k-wheel-sharp-prime-interaction-envelope.md) and [its logarithmic expansion](https://github.com/eliottcassidy2000/math/blob/6d99ad0090bd1c9cde01203dc0e80f3d7ec0de63/research/gilbreath-wheel-prime-interaction-envelope-logarithmic-expansion.md) leave open how much of the loss can be reached with the actual two prescribed five-gap fold windows. Keep both of those windows rigid, including q=2^s. Allow the bridge length to vary by CRT. For every k there are such admissible packets for which
```
0 ≤ S_(k,k+12) − (−log J) ≪ log(2k) + k²/P
```
with any prescribed cutoff P≥4k+100. Here J is joint-to-marginal interaction and S is the exact free envelope. At the same time, all k marginal boosts can exceed any prescribed amount together. The O(log k) gap is smaller than k/(log k)^N for every fixed N, so the full envelope expansion is attained asymptotically in this two-parameter family of genuine marked windows. The one-parameter restriction that ties bridge length to q is not asserted to attain it.

## The single head placement

Use the [rank-k bridge family](https://github.com/eliottcassidy2000/math/blob/5668eb1a7cec64df0c63803c05d250fb659d4be1/research/gilbreath-arbitrary-rank-synchronized-bridge-singular-series.md), but let H be any sufficiently large integer. Use the same two fold rows
```
(1,2,q+6,6,8)  and  (1,2,6,q+6,8).
```
Keep k mandatory prefix sites 0,…,k−1, then start the first window at k. Its endpoint is q+k+23. Give the bridge length H−22 and place the second window at U+k+1 with U=q+H. The optional sites are U,…,U+k−1, all strictly in the bridge when H>k+23. There are precisely m=k+12 mandatory sites. Scale by the odd primorial through 2k+51 and double the half-offsets. This preserves both marked valuation triangles and their distinct first drops, ensures admissibility at the scaling primes, and is invertible at all larger primes. Admissibility elsewhere follows because the count 2k+12 is smaller than p.

Fix a cutoff P≥4k+100. For every prime 2k+51<p≤P impose q≡1 and U≡k+25. The first condition holds for q=2^s by taking s a multiple of all p−1 in this list. For the second one, impose the resulting condition on H by CRT. At each such prime the entire physical pattern, before the invertible scaling, has these ordered groups of residues:
```
0,…,k+1 and k+3;   k+10,k+16,k+24;
k+25,…,2k+24;       2k+26,2k+27,2k+29,2k+35;
2k+42,2k+50.
```
These are pairwise distinct without any wrap, and the middle interval is exactly the k optional sites. Thus every head prime above the fixed short threshold contributes **exactly** the free-packet interaction factor, despite the prescribed fold subwindows.

## Magnify the marginals at a disjoint tail without spending head precision

Pick a finite packet of primes above P with as large a reciprocal sum as needed, possible by the divergence of the prime reciprocal sum. At these primes impose U≡0 by further CRT conditions on H, after q has already been chosen. All ports then collide with their corresponding mandatory prefix sites, so every marginal gets the factor (1−1/p)⁻¹ at every chosen prime. All other marginal factors above the scaling primes admit the positive product lower bound from the rank-k construction, depending only on k. Hence the synchronized marginal requirement can be arbitrarily large. No Chebotarev restriction on the boost primes is needed here: the independent bridge parameter supplies the missing coordinate. Choose a large positive H in the joint class to put the ports inside the physical bridge.

No prime above the fixed scale identifies two ports, so −log J is nonnegative and bounded by S termwise. In the head only primes in the constant-width interval (2k+12,2k+51] may miss their envelope factor; each term is O(log(2k)). Beyond P the whole free envelope is O(k²/P) by the reciprocal-square tail. This proves the claim.

The construction uses the [physical displacement after complementing a bridge](https://github.com/eliottcassidy2000/math/blob/3c6d7f8330dd22ab77e2d6b66594184073de29da/research/gilbreath-all-separations-minimizer-count-and-bridge-subdivision.md), the [joint-veto phase partition](https://github.com/eliottcassidy2000/math/blob/86fc9664941035d752bc5e2ae3490d358023b495/research/gauss-gilbreath-veto-partition-interaction-arbitrary-synchronized-ports.md), and the [profinite palette with prescribed correlations](https://github.com/eliottcassidy2000/absolute-shtuka/blob/b3fb8666c0a2a81153f8288af02222553a453886/sources/project03-arbitrary-closed-projective-limit-palettes.md). Keep the fold windows fixed, then use one independent address to allocate head disjointness and tail coincidence. This is a local singular-series result only; the constructed spans can be very large, and no prime occurrence is asserted.
