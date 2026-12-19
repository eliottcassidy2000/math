# The balanced chord gap process has correlation 2^(−k) at every fixed lag

Let g_i be the successive positive gaps of the balanced palindrome code, indexed in lexicographic address order, and fix an integer k≥1. Then
```
(sum_i g_i g_(i+k)) / (sum_i g_i²) -> 2^(−k).
```
The corresponding centered Pearson correlation also tends to 2^(−k). This extends the [adjacent half-shadow](./erdos-chord-palindrome-adjacent-gap-mixed-moments-half-shadow.md) and uses the [full ordered carry ladder](./chord-palindrome-macroscopic-geometric-carry-shadow.md). The caveat is important: k is fixed, not a growing fraction of the ladder length. This concerns the finite balanced code, not Chan–Pak attainment.

## One large pair has exactly one inward ladder arrow

A gap has pivot P 0 1^a 0^b → P 1 0^(b+1) 1^(a−1). Mark its direction left if b dominates and right if a−1 dominates. Under square-gap weighting the larger length is asymptotic to 2m/3 and the smaller is tight; the free prefix has linearly many ones and zeros with probability tending to one, by the [supercritical saddle](./cauchy-chord-palindrome-supercritical-moment-exact-prefactor.md). On a set of gaps of asymptotically full square mass, the pointed-to k-th gap is therefore 2^(−k)(1+o(1)) times the original gap, uniformly on that set. Moreover it has the *same* direction: the shadow pivot types are (1,b−k) for a left arrow and (a−k,0) for a right arrow.

We also require the last t_m bits of P to contain k+1 zeros, for a slowly growing t_m=o(m), and the shorter carry length to be ≤t_m. This still holds on a set of asymptotically full square mass. For the suffix condition, given the carry type the unweighted free prefix is uniform at a prescribed weight. On the saddle region its density stays away from 0 and 1. The conditional density after square-gap weighting is uniformly bounded relative to that fixed-weight law: the gap is affine in the prefix integer with bounded relative constant on the scale of a full prefix, and a bounded-away-from-zero fraction of prefixes has the first free digit 1, putting its gap at a fixed fraction of the conditional maximum. Thus any fixed-weight suffix tail tending to zero remains negligible under the weighting. The other conditions and uniform o(1) hold by the saddle and the ladder estimate.

Consider two such good gaps at positions i and i+k. If they have the same direction, one points to the other and the other points away. If they point toward each other, the shadow's known direction makes them agree, a contradiction. Finally they cannot point outward. In that case the left gap is a long-zero pivot. Immediately after that pivot its upper word is P 1 0^(b+1) 1^(a−1). Freeze all of P except its last t_m digits. In the resulting free suffix there are only O(t_m) ones, but there are at least k+1 lexicographically greater words with the same frozen prefix: swap the displayed new 1 with each of k+1 earlier zeros in that suffix. The lexicographic block with this prefix is an interval. Hence the next k+1 addresses stay in the block and have only O(t_m) trailing ones. The gap at i+k therefore cannot be a good long-one pivot. This excludes the only way that a good pair could have no inward arrow.

## Sum and center

Write S_m=sum g_i². Summed over good gaps, pointed-to products equal (2^(−k)+o(1))S_m by the uniform estimate. Any pairs with a nongood gap contribute o(S_m), by Cauchy–Schwarz against the o(S_m) square mass of the nongood gaps; each gap is in at most two pairs of lag k. The arrow count above counts every remaining pair just once. This proves the displayed limit. After normalization by 4^m the first moments grow only as O(sqrt(m)), whereas the second moment grows as sqrt(pi m)(4/3)^m. Fixed endpoint omissions have negligible square mass by the same maximum-gap comparison used for lag one. Centering therefore leaves the same limit.

## Finite checks

Use the [exact adjacent-gap replay](./erdos-chord-palindrome-adjacent-gap-mixed-moments-half-shadow.md), but count consecutive windows of length k+2 in its longest-common-prefix split (while keeping the separate length-two run for the denominator). In each window multiply the first gap by the last gap. The same fixed-weight prefix moments still give the exact integer sum. At m=40 the ratios for k=1,2,3,4 are 0.4999999112, 0.2500154929, 0.1250192626, 0.0625205861 rounded down to ten decimal places.
