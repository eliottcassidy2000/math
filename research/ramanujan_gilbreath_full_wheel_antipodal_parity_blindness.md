# Either character parity can hide the marked Gilbreath cut

For the [synchronized 255255 cut](https://github.com/eliottcassidy2000/math/blob/c2283ff5afb751533e205c23e72a8cf2dd2ed6f9/research/nine-clock-joint-petersen-seams-divisor-obstruction-and-residue-fence.md), keep the coordinates u=p/4 modulo W, and its marked set A defined by [u−5141]_W≥127627 among units. The [six-axis checkerboard](https://github.com/eliottcassidy2000/math/blob/4dd774611c0b89c342007abcd00ab46bfb6f84ab/research/gilbreath-full-conductor-blind-spot-in-proper-wheel-margins.md) shows that even all proper margins together do not recover the cut. The sharper obstruction here is that they still do not recover it if one adds the **entire even sector**, or if one adds the **entire odd sector**, of full-wheel Fourier data. This concerns this marked interval read. It does not neutralize the [separate mod-15 route veto](https://github.com/eliottcassidy2000/each-problem/blob/60635dc1cc0d83d373f6138214d41e949bec7d5a/gilbreath/three-loss-proper-wheel-route-cuts-and-full-conductor-blindness.md).

## Two independent exact ambiguities

There are 1440 paired-coordinate cubes. Use the sign s(u)=product of the six local signs, positive on the odd member of each pair (1,2),(3,4),…. Let D_j be the alternating A-total on cube j using the lexicographic mixed-radix index. Negation sends j to 1439−j and preserves s, because it flips the local sign six times. Use a coefficient on cube j and its negative on cube 1439−j to change only the **odd** part of the histogram. Use equal coefficients to change only the **even** part. In both constructions all proper margins are fixed.

Across the 720 cube pairs the sums of absolute alternating A-totals are 6291 for odd changes and 849 for even changes. Both have a cube pair with signed total ±1 (50 odd and 299 even). For either construction start with the uniform floor histogram plus the 84020 remainder counts at one unmarked unit, as in the original note. Its A-total is 172838627541. To raise it to 172872095063, use common amplitude on each cube pair with the gain-maximizing sign, then repair the remainder on a gain-one pair. For the odd construction the quotient and remainder are 5319 and 5693; for the even construction they are 39419 and 791. In both cases the maximum absolute adjustment is below the floor count 3751571. Reduce the extra amplitude by one to obtain a second positive integer histogram with marked total one below threshold.

Thus in the odd construction every antipodal-pair sum n(u)+n(−u) is the same between the two histograms (equivalently all even characters agree). In the even construction every antipodal difference is the same (equivalently all odd characters agree). Knowledge of either whole sector plus all proper margins really can miss the one-unit threshold. Positivity and any pinned endpoint remain possible. These witnesses are histograms, not prime blocks or low-cost gap walks; in particular the mod-15 margin of the baseline remains unchanged.

## Sharp parity-dependent support: 64 versus 128

The [unrestricted blind trade](https://github.com/eliottcassidy2000/math/blob/064a10a16ab93dc436ad0684223d0eb992a82505/research/gilbreath-wheel-blind-trade-minimum-support.md) needs 64 residues. Requiring the trade also to preserve every even character **doubles** the minimum to 128. Requiring instead preservation of every odd character leaves the minimum 64.

In general consider a nonzero array with all proper margins zero on d axes with fixed-point-free antipodal involutions. Every nonzero slice in any axis has all its own proper margins zero, so inductively has at least 2^(d−1) support. If the array has antipodal parity ε, its nonzero slices in the chosen axis occur in antipodal pairs. With four or more slices its support is at least 2^(d+1). With only two slices they are negatives by zero marginal, so one slice alone has antipodal parity −ε on the remaining axes. Thus if ε≠(−1)^d, the mismatch persists in the smaller dimension and the doubled bound follows by induction. At d=1 a mean-zero array of even parity needs at least two antipodal pairs. This also proves the ordinary 2^d bound by induction without a parity assumption.

Both sharp supports change the specified mark by a unit. In the order 3,5,7,11,13,17 write Δ_p(a)=δ_a−δ_(p−a). The even trade ∏ Δ_p(1) gives −1. The odd trade is
```
 Δ_3(1) (δ_1+δ_4−δ_2−δ_3)_5 Δ_7(1) Δ_11(1) Δ_13(4) Δ_17(6),
```
which gives +1. Summing the mark on the displayed products by CRT gives the two values. Their coefficients are ±1, so the sharp integer numbers of units moved are respectively 32 and 64. Applying the small trades to the threshold histograms above gives a one-unit change with the sharp support, not just a threshold crossing somewhere.

## How unevenly is the cut split?

Let P be the product of the six centered coordinate projections on uniform CRT units, and R act by u↦−u. The primitive conductor W part of the indicator splits into P(I±R)1_A/2. Exact squared norms are

    even:   12476543 / 4246732800
    odd:  1142488649 / 8493465600.

The odd share is about 97.86%, but no amount of precision on it alone recovers the cut without an even allowance. This gives a quantitative basis for using parity-specific estimates if attempting the full-wheel cut, while prioritizing the much larger margin at mod 15. The [overlapping interval certificate](https://github.com/eliottcassidy2000/math/blob/9adaa6b7600b5e8833e26b2fba81ca56e2eeade7/research/weil-gilbreath-overlapping-arc-reports-exact-tariff.md) remains an independent route: reporting actual marked intervals is not equivalent to supplying one character parity.

Replay: enumerate units u; assign the sign and cube index as in the source. Build an array in lexicographic order of the six local unit values, then center each axis by replacing every entry z by (p−1)z minus the axis-fiber sum. The resulting array v has common denominator 92160. For index i add or subtract v[92159−i]; sum the squares and divide by 4·92160³. For integer witnesses compute D_j±D[1439−j] on j<720, total their absolute values and count absolute ones. No input here assumes random primes.
