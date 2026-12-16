# Actual Collatz mergers exhibit a joint high-bit, crop, and fault tradeoff

Combine the [lifted merger progressions](https://github.com/eliottcassidy2000/math/blob/557e25d86d3feddf3d8c5634a5f9e3020543e1f2/research/collatz-actual-mergers-unbounded-bit-position-square-aperture.md), [Ford crop obstruction](https://github.com/eliottcassidy2000/math/blob/1685f279ef2617687979afad9c3f428eda292b98/research/collatz-actual-mergers-density-one-parity-crop-gap.md), and the [one-fault cutoff](https://github.com/eliottcassidy2000/math/blob/3e866c56d0f31e1e00536976daf9f0b028374e01/research/collatz-merger-read-minimal-radius-one-fault.md). The phenomena need not be exhibited on different examples. A density-one subset in suitable growing merger progressions simultaneously has a diverging selected bit position, a diverging crop penalty if that bit is unavailable, and a bounded extra crop for any fixed fault budget once it is available.

## Growing bit position and growing multiplicative penalty

Fix a large dyadic range [X,2X], and choose any nonnegative even k. Set D=2^k. The two actual lifted families supply all sufficiently large smaller orders m in one class modulo L_0=1536D, with gap g=12D; the initial threshold is O(D) because the original merger progression is fixed. Their first potentially distinguishing bit at a common single wrap is zero-indexed k+2.

For a crop L between sqrt(X) and X, equality of the two quotient floors makes the entire lowest k+2 bits agree, because 2^(k+2) divides g. Thus a separating product P must hit jm<=P<j(m+g) for some j<=L²/X. For a given (P,j), the eligible smaller orders in the *specified* progression lie in an interval of length g, so there are at most **one**, not O(g), since g<L_0. Using [Ford's product count](https://annals.math.princeton.edu/2008/168-2/p01), the relative exceptional proportion in this progression is at most
```
O( D K^4 / ((log X)^delta (log log X)^(3/2)) ),
L=floor(sqrt(2X) K),
delta=1-(1+log log 2)/log 2.
```
The denominator for this proportion is of order X/D when D=o(X). The numerator first counts at most (L²/X) A(L²) pairs of product and wrap, and this remains valid when numerous wraps fit in the crop. Here K may be any fixed power of log X. In particular if D K^4 <= (log X)^delta, the exceptional proportion is o(1), including equality in the power budget. One choice is k the nearest lower even integer to (delta/2) log_2 log X, and K=(log X)^(delta/8). Both the selected bit position and the relative crop penalty then go to infinity on these same actual mergers. This is relative density in the displayed progressions in each dyadic range, not along an individual orbit.

## Faults correlated across the transposed cells

Put R=ceil(sqrt(m)) and d=R²−m. A bit below k+2 cannot help at any of the small apertures here on the preceding density-one set. Once bit k+2 is available, a cell whose product is at least m at radius R+u distinguishes on that set, provided R+u<=L and (R+u)²<2m. There are no straddling products in this crop on that set, so both tables wrap once and their difference is g, which flips exactly this bit mod 2^(k+3). More generally, for any m, a three-or-higher sufficient precision of k+3 low bits distinguishes whether the cell straddles or both wrap.

Count distinct products, not independent copies of the same answer. Write the two factors as R+u−i and R+u−j, with i,j nonnegative. If their sum is at most 2R−2, their product is at most (R−1)²<m. Hence all eligible products have i+j<=2u+1. For the remaining factors,
```
P = R² + R(2u−i−j) + (u−i)(u−j).
```
Assume R is larger than a fixed constant times (u+1)². The final term is O((u+1)²), so away from an O((u+1)²) window at d=0 or d=R:
- If 0<d<R, eligibility is exactly i+j<=2u.
- If R<d<=2R−2, eligibility is exactly i+j<=2u+1.

Products on distinct diagonals cannot coincide because their R-sized principal differences dominate the O((u+1)²) offsets. Within one diagonal the only repeats are the transposed factors, by the quadratic with given sum and product. The counts of independent *product* sites are therefore (u+1)² and (u+1)(u+2), respectively. If ordered transposed cells count independently the corresponding counts are binom(2u+2,2) and binom(2u+3,2).

For fixed e wrong reports and s erasures, the exact generic offset u is the least for which the relevant count reaches 2e+s+1. This follows from two-word Hamming decoding; below this count a fixed report bank is incapable of uniquely deciding the pair. In the correlated model a whole product is one report, irrespective of how often its transposed address is read. For one wrong product report, **u=1 generically in both halves**; Euler's half-density u=0 case relies on treating transpose as independent. For every fixed budget the excluded deficit windows have negligible relative density because L_0 is polylogarithmic and the square shells have length of order R; the two halves have relative density 1/2. Thus the high bit saves a divergent relative crop even when product faults must be corrected. No claim here is about physically editing an orbit.

Archive transfers: [Tate thickness](https://github.com/eliottcassidy2000/math/commit/861a3a86098bfba6b85fedb22d0408bcf4baff2e) distinguishes the presence of a defect from its depth; [the two halves of a physical matrix](https://github.com/eliottcassidy2000/math/commit/6d65d97821f7ddb5db7af8a7a290b295cbd0e5bd) warn that reflected coordinates are not necessarily independent observations; [the marked Fermat/Bott clock](https://github.com/eliottcassidy2000/math/commit/8ee13e71f68aed5d2cf78c50dd4e42897061bfed) suggests anchoring the bit height before projecting the table to low residues.
