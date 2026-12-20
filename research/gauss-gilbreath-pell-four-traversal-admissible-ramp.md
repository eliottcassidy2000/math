# Pell caps allow four triangular traversals

Extend [Littlewood's third traversal](https://github.com/eliottcassidy2000/math/blob/e11bcc607c7e8faf25befbe43a755fcf11b9284a/research/littlewood-gilbreath-fixed-cap-triple-triangular-ramp.md). There are infinitely many attained caps H for which an all-prime-admissible positive half-gap word reaches **H−2 at depth 4H−7**. The caps lie on a Pell suborbit, not all residue classes or all large caps.

Take u²−2J²=−1 with positive u,J, impose J≡1 modulo the product of odd primes below 211, and put H=J+1. The word is
```
H, 1,…,J, J−1,…,1, 2,…,J, J−1,…,1.
```
Its length is 4J−2. Its first difference row starts with H−1 and then has all ones. The second starts with H−2 and then has all zeros, so the left endpoint spike persists to depth 4J−3=4H−7. Infinitely many suitable J arise from (u,J)=(1,1): multiply u+J√2 by successive powers of 3+2√2. This acts by an invertible integer matrix modulo the fixed small-prime product, so a fixed positive iterate returns to (1,1) and its positive multiples give unbounded J. Use J>1.

## Four signed residue images

For an odd prime let T be the full triangular residue set. In half-gap offsets the four arms occupy subsets of
```
H+T, H+J²−T, H+J²−1+T, H+2J²−1−T.
```
There is also the initial zero. To omit H+t put z=8t+1. The four affine functions required to be nonzero nonsquares are
```
z, C−z, z−E, C+E−z,
C=8J²+2, E=8(J²−1).
```
Their roots are 0,C,E,C+E. In the large-prime range p≥211, C−E=10 precludes one pair of collisions. If E=0 the equal-sign forms duplicate. If C=0 then −1 is a square since (2J)²=−1. If C+E=0 the same is true because the Pell equation gives
`8J²−3=(2u)²+1`,
and C+E=2(8J²−3). Thus every opposite-sign collision has matching square classes. In all collision cases discard the duplicates, leaving at most three distinct roots and no inconsistent condition. This removes the new obstruction from the fourth arm; a generic J need not do so.

For four distinct roots, expand the product of (1−χ)/16. The six pair sums have absolute value at most 1. The four cubic sums have absolute value at most 2√p, and the quartic one at most 2√p+1, by the genus-one Hasse bound (the two points at infinity in the quartic case account for the extra 1). Deleting the four roots costs at most 2. Thus the count of common nonzero nonsquares is at least (p−39−10√p)/16, greater than 1 for p≥211. For two or three distinct roots the analogous weaker bound at this same threshold also exceeds 1: expand the two- or three-factor product, with at most three pair sums and one cubic sum, and subtract at most half the number of roots. Hence there are at least two marked misses, and the initial zero fills at most one.

At the primes below 211, J≡1 and H≡2, so the four images reduce to two: 2+T and 3−T. For p≥11 the two nonsquare tests z and 10−z have at least (p−5)/4>1 common solutions by the elementary quadratic character count in the three-arm proof. At p=3,5,7 use t=2,2,4 respectively; both t and 1−t are absent from T, and 2+t is nonzero. Parity handles prime 2 (ordinary gaps double the half-gap offsets). This proves admissibility at every prime without realizing a consecutive-prime block.

Archive links: the [Fermat–Paley ladder](https://github.com/eliottcassidy2000/math/commit/787a2f04b521f7ae818d248c42106bf22814070b) motivates naming the square class rather than its magnitude, the [signed triangular coordinates](https://github.com/eliottcassidy2000/math/blob/5c11248f3481e8c17027a2a070953d6df2c995b1/01-canon/theorems/THM-3333-gaussian-square-farey-pythagorean-triangular-light-cone.md) give the four affine tests, and [compatible square-class signs](https://github.com/eliottcassidy2000/math/commit/0c5b1740a34a2fa5e6d9c124aa0fe45beaccdc33) distinguish a harmless duplicated form from an incompatible opposite-sign one.
