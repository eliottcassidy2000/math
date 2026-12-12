# Sharp single-digit fan coefficient at every odd order and every fixed error budget

Fix e≥2 and let r_e(n) be the minimum number of extra legal fans needed to correct e arbitrary wrong orientation bits above the n cyclic-interval fans, keeping the entire old comparison bank. Put t=floor(sqrt(2e/3)). Then along **all odd n**,
```
r_e(n) = t log₂ n + O_e(log log n).
```
The upper bound uses only extra-to-old reads; the lower holds even with extra-to-extra. This extends the [all-odd result through 23 errors](https://github.com/eliottcassidy2000/math/blob/b2efb8febfef6bc17197e139b9c3bcc45446e730/research/cyclic-fans-tripartite-thresholds-seven-to-twenty-three.md) and the parallel [prime-Mersenne upper bound](https://github.com/eliottcassidy2000/abstract-structures/blob/c563ea882e51798dd7a5be5d8c7de4edad3239b7/staircase-moments/balanced-bch-fan-sidon-upper-bound.md). The added ingredient is a uniform Weil bound for **every fixed number of odd moment blocks**, which makes the local balance repair available without any power-permutation requirement. This is not a statement about exact-valued reads.

## 1. Avoiding short sums is enough even after local repair

Let M be a nonzero Eulerian binary difference graph with at most 2e old edges, as in the [one-digit model](https://github.com/eliottcassidy2000/math/commit/462ba9ac9b46065986b25eda0fd427805f1d10ee). Then either a row has a nonempty support of even size ≤2t, or two distinct rows differ on a nonempty even set of size ≤2t. Indeed if all positive degrees are ≥2t+2, the number h of touched vertices satisfies h≤3t+2, since 2e<3(t+1)². On those vertices, the complements of the row supports (including the roots themselves) have size ≤t and the same parity. They cannot all coincide, as each contains its own root and that would make every old row empty. Two unequal complements therefore have nonempty even symmetric difference of size ≤2t. (This is the short-witness form of the [sharp invisible-graph lemma](https://github.com/eliottcassidy2000/math/commit/d18e1d3e4e6aaa46b541f19869840641aaf12027).)

Thus it is enough for the final fingerprint XOR of every nonempty even set of ≤2t ports to have Hamming weight at least e−1. Every column active in one such row or row difference has at least two nonzero entries in MW, since 1ᵀM=0. The cross readings therefore change in at least 2(e−1) positions, and the old nonzero Eulerian graph changes at least three. In total there are ≥2e+1 differing bits.

## 2. Build dense-margin abstract labels over the smallest enclosing field

Take k=ceil(log₂ n), N=2^k, and label all elements x of F_N by the t field symbols
```
x, x³, x⁵, …, x^(2t−1).
```
Encode their tk binary coordinates by a systematic binary linear code of distance D=e−1+2t and length tk+O_e(log k), using only nonzero linear coordinate forms. Such a code follows by appending enough random parity forms: the polynomially many nonzero systematic vectors of weight <D each have exponentially small chance of too few appended ones. An XOR of any nonempty even subset of ≤2t distinct labels is nonzero before encoding: a vanishing XOR kills the displayed odd moments, squaring gives all intermediate even moments, parity gives moment zero, and the corresponding Vandermonde matrix forces the nonzero all-ones coefficient vector to vanish. After encoding every such XOR has weight ≥D.

A nonzero linear output bit has the form Tr(P(x)) where P has only odd positive powers of degree ≤2t−1, by the nondegenerate finite-field trace pairing. Its nonzero leading monomial has **odd** degree d. If d=1 it is exactly balanced; otherwise
```
|Σ_x (−1)^Tr(P(x))| ≤ (d−1) sqrt(N).
```
Indeed the Artin–Schreier curve y²+y=P(x) is geometrically irreducible, has genus (d−1)/2 and a unique point at infinity for odd d. Its rational point count differs from N+1 by the displayed sum, so Hasse–Weil gives the estimate (see the [Artin–Schreier character-sum method](https://drops.dagstuhl.de/storage/00lipics/lipics-vol374-icalp2026/html/LIPIcs.ICALP.2026.68/LIPIcs.ICALP.2026.68.html)). No x↦x^j needs to permute the field, and this is why composite k and incomplete prefixes are allowed.

Assign n of the N labels to the old ports by a uniform random injection. Each encoded column has physical-coordinate weight n/2+O_t(sqrt(n)) in expectation, and variance O(n). A Chebyshev/union bound puts every column within O(n^(2/3)) of n/2 with probability 1−o(1). Conditional on such a weight, its bits on the cyclic ports are a uniform slice.

## 3. The local window repair preserves the short-XOR margin

Use the [two-tap balanced-window repair](https://github.com/eliottcassidy2000/math/blob/37e2cca276cbdd60b13bffaf08ead5312379f4fd/research/cyclic-fan-balanced-sidon-six-error-transition.md). Let m=(n−1)/2, T the cyclic shift in the chosen orientation, and P₀=1+T+⋯+T^(m−1). A prospective fingerprint column w corresponds to physical fan bits a=P₀w, up to constants. Since n is odd, choose the complement of a if necessary to set its weight parity equal to m; constants cancel on all even tests.

For clarity the reservoir estimate uses only the preceding uniform-slice condition, not independence of the columns. Conditional on |w|=n/2+O(n^(2/3)), pair minority bits with opposite majority bits uniformly, leaving O(n^(2/3)) unpaired. Give each pair an independent sign. The marginal parity bias of any nonempty proper subset is O(n^(−1/3)): it vanishes unless no pair crosses that subset. For a subset of size O(log n), test one designated site; otherwise expose O(log n) designated inside sites after replacing the subset by its complement if needed. A noncrossing exposure has probability bounded away from one, and at least half the designated sites generate exposures. Adjust the constant in the logarithm to make the large-subset probability smaller than n^(−1/3). Applying this to each window and to the symmetric difference of each pair of distinct windows gives mean n/2+O(n^(2/3)) and variance O(n^(5/3)) for |a|. Thus simultaneously for O_e(log n) columns we can arrange |a|=n/2+O(n^(11/12)).

The repair identity P₀(1+T)=1+T^m means that editing two adjacent sites of w flips exactly two physical sites at gap m. Those two windows cover all but one site, so the total number of agreeing physical pairs is n/2+O(n^(2/3)); their 11-minus-00 count is 2|a|−n. Hence each type has a linear reserve. Flip 00 or 11 physical pairs as needed to reach exactly m, using the corresponding adjacent edits of w. Globally forbid reuse of any fingerprint site (across all columns). The total of O_e(n^(11/12)log n)=o(n) edits and forbidden sites spoils only o(n) candidate pairs at any stage, so every correction succeeds. Each resulting physical fan is legal; each old fingerprint has changed in at most one bit. An even XOR of at most 2t fingerprints therefore loses at most 2t weight, retaining ≥D−2t=e−1. Section 1 gives minimum distance at least 2e+1 with t ceil(log₂ n)+O_e(log log n) extra fans.

The [sunflower lower bound](https://github.com/eliottcassidy2000/abstract-structures/commit/ad2f8d0c97399c935fc7ec1d700663febb05) gives t log₂ n−O_e(1): a three-sunflower of t-subsets in a fingerprint XOR class leaves three equal-sum petals hiding a complete tripartite graph with at most 3t²≤2e old reads and no new reads. The first new regime beyond the previous all-odd theorem is coefficient four for **24 through 37** wrong bits. These statements are asymptotically sharp in the coefficient; they do not determine the additive overhead or the optimal finite bank.
