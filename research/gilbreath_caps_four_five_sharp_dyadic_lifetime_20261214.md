# Caps four and five have sharp cyclic dyadic lifetime 2P−1

The [cap-three theorem](https://github.com/eliottcassidy2000/math/blob/e1c8ad374a21efdf41c817b45c7050cb27050941/research/gilbreath_cap_three_gated_second_color_and_sharp_dyadic_lifetime_20261214.md) gives lifetime 2P−2 for cyclic adjacent absolute differences at dyadic order P. For every power of two P≥4, the maximum time to the zero row for integer tapes of cap four **or** five is exactly **2P−1**. The same tape (4,2,1,0,…,0) attains both. At P=2 the sharp lifetime is two.

## Upper bound, according to two binary reads

First recall why a cap-two tape dies by row P. If all entries are 0 or 2, it is a scaled binary tape. Otherwise every circular ancestor interval at row P−1 contains a 1, so the [top-cap lemma](https://github.com/eliottcassidy2000/math/blob/e9ebbe64cc6e27f7b91f08e998b179d37936bcac/research/gilbreath_arbitrary_cap_maximum_runs_truncated_mergers_20261214.md) excludes 2 there. Parity at row P−1 is constant (it is total top parity), so the row is constant 0 or 1 and the next is zero.

For cap four or five, if the total top parity is even, at row P−2 both alternating-class parities coincide. This follows from the binary Pascal stencil: P−2 has precisely all offsets of even parity as submasks. The actual row is then c+2b for common c in {0,1} and b a cap-two tape. Taking any positive number of subsequent differences discards c and scales the differences of b by two. The preceding bound thus gives zero by 2P−2.

If the total top parity is odd, row P−1 is all odd. At cap four its entries lie in {1,3}. At cap five the same holds provided there is an intermediate top input: every interval at that depth contains it, ruling out 5. Otherwise the entire tape is five times a binary tape and already dies by P. In the {1,3} case the row is one plus twice a binary tape, so it dies at most P further differences later. This proves 2P−1.

## Sharp witness: a traveling front across the zero gap

On the doubly infinite tape with (4,2,1) at sites 0,1,2 and zeros elsewhere, row t has the three consecutive values (4,2,1) at sites −t,−t+1,−t+2, is zero to their left, and is binary to their right. This is an induction: each new front starts at the difference of 0 and 4, then sees |4−2| and |2−1|, then differences of binary values. Its nonzero support is contained in [−t,2]. On the P-cycle up through row P−3, this description applies without overlap, since the P-translates of those support intervals are disjoint and previous-row intervals have at least one zero separating them. The three values in row P−3 therefore begin at site 3 modulo P, and the rest of that row is binary.

The site just before this front, site 2, is 1: its binary parity sees the sole original odd input at offset zero, and it is outside the three-site front. Taking the next difference therefore produces a 3 at site 2, a 2 at site 3, a 1 at site 4, and binary values elsewhere. Row P−2 has parity one precisely at the even sites by the single original odd input and the even-offset Pascal mask. In particular site 1 is zero, and the entry at site 4 (read modulo P) is indeed one. At row P−1 the difference across sites 1 and 2 gives 3, the two other pairs touching the front give 1, and all other entries equal 1 by the global odd-parity read. Thus row P−1 is one plus twice a single binary pulse. That pulse has exact lifetime P: its (P−1)st difference is the all-one row, and its Pth is zero. The original tape attains 2P−1.

The first stage protects the ordered front (4,2,1), not just a cap-four flag. The next stage uses the parity read at the seam, then the binary pulse clock. This is a cyclic finite-tape result; it neither bounds actual prime-gap input by five nor proves Gilbreath's conjecture.
