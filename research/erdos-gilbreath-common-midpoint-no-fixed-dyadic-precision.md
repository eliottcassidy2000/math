# No fixed dyadic precision suffices for the common-midpoint observer

The [mod-32 midpoint gate](https://github.com/eliottcassidy2000/math/blob/9edbd9cea9b47b378437f40844e5ddcad599831f/research/weil-gilbreath-deep-rough-common-midpoint-dyadic-gates.md) sharpened the [single-diagonal adjacency observer](https://github.com/eliottcassidy2000/math/blob/20b750b28e636e9ac78079f699d22c4c11a9582c/research/nemenyi-gilbreath-deep-rough-adjacency-two-residue-gate.md). Is mod 32 or some later power of two the last useful bit for the **joint residue observer**? No: an explicit packet first fails at an arbitrarily high prescribed rung, even while every pair passes at all precisions. This is an exact local obstruction on candidate labels, not a claim that these whole packets occur as the survivor set of a prime sieve.

## The test and the packet

On the 1-mod-8 branch a putative odd product N=A²−b² has A odd and b divisible by four. For a bank N_h=C−16h with C≡1 mod16, a common midpoint modulo 2^r (r≥4) exists exactly when there is one T modulo 2^(r−4) for which every T+h is a square:
```
A² = C+16T,       b_h = 4 times a square root of T+h.
```
This equivalence is exact: every unit equal to 1 mod8 is a square modulo every power of 2 there, so the choice of T imposes no separate constraint on A. The reverse follows by subtracting the common C and dividing by 16. Positivity of the labels can be obtained just by choosing C large; the observer only uses their residues.

For k≥1 use the k+3 offsets
```
H_k = {0,1,4,…,4^k, 2·4^k}.
```
Their first incompatible original modulus is precisely 2^(2k+6). At one bit less take T=0: all marked offsets are squares except 2·4^k, which vanishes modulo 2^(2k+1). This passes every smaller precision as well.

For failure, suppose every T+h is a square modulo 2^(2k+2). Inductively suppose 4^j divides T, for j=0,…,k−1. Dividing the three square tests on offsets 0,4^j,4^(j+1) by 4^j gives square tests on U,U+1,U+4, where U=T/4^j, at precision at least mod 16. If U is odd, U and U+4 cannot both be odd squares since all odd squares are 1 mod8. Thus U is even, so its square test forces U to be divisible by four. This inducts up to 4^k|T. But now T/4^k and T/4^k+2 would both have to be squares modulo 4, impossible.

## Pairwise tests do not see it

For k≥1 every pair of offsets differs either by an odd integer or by a multiple of 4. Both types are differences of two integer squares: use ((d+1)/2)^2−((d−1)/2)^2 for odd d, or (m+1)^2−(m−1)^2 for d=4m. Therefore each pair separately admits an integer translate into squares; taking a 2-adic root for C+16T then gives a common midpoint for that pair at every finite precision. The full bank nevertheless fails first at the prescribed rung. For k=1, already the four original labels C,C−16,C−64,C−128 pass mod128 and fail mod256.

This is a named-address echo of the Ferrers carry hierarchy: each pair of neighboring scales enforces one more zero base-four digit in the common translated square coordinate. The witness at the deepest scale can be harmless until all those forced digits are kept. It is a failure of pairwise gluing, not a new primality algorithm. To turn this into a Gilbreath adjacency certificate one must still realize the marks as rough survivors in a physical one-midpoint window. Neither modular consistency nor modular failure by itself supplies such a realization.
