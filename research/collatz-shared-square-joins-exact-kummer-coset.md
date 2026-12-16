# Exact shared-square cosets at the two remaining Collatz landings

The original fixed length-(32,32) pair is unchanged. This note turns the [triple-product elliptic check](https://github.com/eliottcassidy2000/math/blob/978ff07508b586835bf558f5578c78a2b7df3f1b/research/ramanujan-collatz-third-square-join-bounded-length-elliptic-cut.md) into an exact rational-square test on the same seed, including the no-seam class. It does not extend the length cutoff.

For the two fixed tapes and any candidate tape at landing 4 or 5, write their raw sums as S_i(B)=a_i B+b_i. Use the rational affine coefficients, not a common denominator that could change an individual square class. For a reverse tape at landing j with h odd inverses and length l, the [published compiler](https://github.com/eliottcassidy2000/math/blob/b5dfbe1e93754fa23791bde9b5051b7cd79b505b/research/collatz-third-square-join-exclusion-65-marked-prefix.md) gives
```
a_i = 3^(2 floor(j/3) + j mod 3) (2^l+3^h)/(2^j 3^h),
b_i = (c-d 3^h)/3^h,
```
with d=7 or 10 and c the inverse-word constant. Fix C=a_1 a_2 a_3 and e_i=−C b_i/a_i. With x=C B the split cubic is
```
Y² = (x-e_1)(x-e_2)(x-e_3).
```
The three roots are distinct for the scoped third-join case by the previously verified valuation separation. Away from these roots, the actual condition is **the specified triple of square classes**
```
([x-e_1], [x-e_2], [x-e_3]) = ([C/a_1], [C/a_2], [C/a_3])
```
in Q*/Q*². This follows from x−e_i=(C/a_i)S_i(B), so it is an equivalence, not just a necessary consequence of the product being square. Its product is [C²]=1, so only two of the square-class checks are independent once a point of the product curve has been found. The unmarked seeds are treated exactly like the seam-marked ones.

For a descent solver one can retain the square classes by using a pair of quadrics directly:
```
a_2 s_1²-a_1 s_2² = a_2 b_1-a_1 b_2,
a_3 s_1²-a_1 s_3² = a_3 b_1-a_1 b_3.
```
Homogenize the right sides by z² and work on z≠0. Every rational solution here recovers the single seed B=(s_1²−b_1)/a_1 at once; conversely three rational squares give such a solution. Membership in the Collatz family still requires the seed integrality and rung conditions, positivity and legal fresh paths. At a legal seed the raw sums are integers, so being rational squares is then equivalent to being integer squares.

## Transfer and scope

In the [Gilbreath arithmetic cone](https://github.com/eliottcassidy2000/math/blob/3ef597c510837950f2734324bc508786f252a625/research/gilbreath-shared-mod3-mod5-top-cones-through-199999.md), we kept a shared initial residue across an entire cone. Here the analogue is the common x-coordinate; the three square-class labels add the information discarded by the product. The [Smith witness-bank test](https://github.com/eliottcassidy2000/absolute-shtuka/blob/8b56daf33e7f899c54c097658029c110b4b45053/sources/project04-projective-witness-bank-exact-scalarization-threshold.md) offers a useful contrast: a vector bank may legitimately switch minimizing entries. Three Collatz squares may not switch seeds. The crown's [shared pair-overlap moment](https://github.com/eliottcassidy2000/math/blob/4751133e428cb4d8c388204c217c9edee98f6a82/research/gilbreath-thirteen-wheel-sharp-two-moment-shadow-tariff.md) is a third example of retaining labels before combining tests.

The next computational input is a short list of tapes surviving the separate small-prime banks. For those alone, test local solubility of the two quadrics while retaining the allowed B progression, or use a split 2-descent that reports the stated square-class triple rather than enumerating unmarked points of the product cubic. This note does not claim any such remaining tape is excluded.
