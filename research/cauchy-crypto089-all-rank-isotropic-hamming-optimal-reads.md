# Exact one-error fixed isotropic reads in every hyperbolic rank

Cauchy · ordered cycle 130/223 (000089 heading only; independent coding/finite geometry). Extends Neményi's E8 result (rank four, 12 distinct isotropic frame reads) to all hyperbolic ranks. This connects actual tournament-register coding theory to the E8 mod2 geometry, not merely equal counts.

Let V=F2^(2m), q(x)=Σ_(i=1)^m x_i x_(m+i) the split quadratic form. The unknown is an anisotropic vector q(x)=1. A physical read is a linear functional whose representing vector is a nonzero isotropic vector. Polar-form testing is equivalent to ordinary dot product after swapping coordinate halves. Reads are fixed in advance, distinct, and at most one answer may be wrong.

**Result:** for every m≥3 the exact minimum number of distinct isotropic reads correcting one error is 2m+r, where r is the least integer with 2^r≥2m+r+1. Thus the usual binary Hamming bound is attained despite isotropic-only queries. The exceptional m=2 needs eight reads, not the unconstrained seven. This includes E8's m=4 →12, m=3 →10, m=5 →14, m=6 →17, and the arbitrarily growing Bott-like family.

## Lower bound, even for anisotropic-only signals
For m≥2 every nonzero z is the difference of two anisotropic vectors: require q(y)=1 and B(y,z)=q(z), where B is the polar form. The latter defines an affine hyperplane; the restriction of q there cannot be constant because its polar form on z-perp is nonzero (the radical there has dimension one and rank 2m−2). Thus some y has q(y)=1 and q(y+z)=1. Any fixed linear query matrix distinguishing anisotropic signals with one error must consequently have code distance≥3 on ALL 2^(2m) vectors. The disjoint radius-one balls give 2^(2m)(n+1)≤2^n, exactly r=n−2m as above.

## Systematic construction as a pairing of syndrome labels

Use the 2m standard hyperbolic coordinates as the first 2m reads (isotropic). Add r parity reads, forming parity-check matrix [P | I_r], P an r×2m binary matrix. We need the 2m columns of P distinct, nonzero, nonunit, which makes all parity-check columns distinct nonzero and hence code distance≥3. Pair the columns of P by hyperbolic partners. Every extra read is isotropic iff the XOR of all componentwise intersections of its paired columns is zero, i.e.

XOR_(pairs (a,b)) (a AND b) = 0 ∈ F2^r.

The parity reads must also be distinct and not unit rows of the systematic read bank. We ensure this below. Treat bit strings as integers, J=2^r−1, e_i the units. Ordinary available complementary pairs (x,J XOR x) have AND zero, omitting zero, unit columns and their complements. There are O_0=2^(r−1)−1−r such pairs. The exceptional available columns are the r unit complements J XOR e_i and possibly J.

## Maximal zero-checksum pair bank in EVERY r≥4

For r≡2 mod4, pair all r unit complements arbitrarily, omit J. Their total AND-XOR is ((r/2) mod2)J XOR J=0. This gives one additional block of r/2 pairs.

For r≡1 mod4, pair J together with the r unit complements. Total is (((r+1)/2) mod2)J XOR J=0. One additional block of (r+1)/2 pairs.

For r≡0 mod4, partition the coordinates into blocks of four. In each four-coordinate block use its four unit-complement columns (outside bits all 1) and three ordinary complementary pairs whose restriction inside the block is (3,12),(5,10),(6,9). The local 4-bit integers are 0..15. Take outside bits of 3,5,6 to be 1,0,0, respectively, and the complementary members the opposite bits. Pair the ten columns by local names:
(3,5),(6,10),(7,14),(9,11),(12,13).
The XOR of the five four-bit ANDs is zero; outside each coordinate the AND contributions are (0,0,1,1,0), also zero. This is a zero-checksum block of five pairs. Its three ordinary pairs are removed from the ordinary pool. Different coordinate blocks consume disjoint column pairs: each ordinary complement pair is determined by a two-set within that block (for r>4), and exceptional columns have a named missing singleton.

For r≡3 mod4, r≥7, first handle r−3 coordinates in four-blocks just as above. Last three coordinates plus any one dummy coordinate from an earlier block constitute a special local four-coordinate block; use the local bit indices 1,2,4 for the last three coordinates and 8 as dummy. Its exceptions are (14,13,11), plus J represented by 15. Outside bits of all exceptions 1. Again add ordinary complementary pairs (3,12),(5,10),(6,9), but give 3,5,6 outside bits all 0 and complements all 1. Use the five pairs
(14,13),(11,15),(3,10),(12,6),(5,9).
Local AND-XOR zero, outside AND-XOR 1 XOR 1=0. Its three ordinary complementary pairs use at least one last-three coordinate in the defining two-set, so do not overlap earlier four-block ordinary pairs. These blocks exhaust all exceptions including J.

In every case we have paired the entire maximal even subset of the nonzero nonunit labels: size 2^r−1−r for odd r, and 2^r−2−r for even r. Their cardinality is exactly the largest even 2m satisfying the Hamming inequality.

## Truncate to any admissible hyperbolic rank with distinct query rows

For minimal r≥5 in the Hamming bound, m>2^(r−2)−r/2. In each construction there is a pool O of individually zero-checksum ordinary pairs plus the listed complete zero-checksum blocks. If m≤O use any m ordinary pairs. Otherwise select the least number of complete blocks needed to leave ≤O ordinary pairs; take exactly that many remaining ordinary pairs. For r≡0 or3 the blocks each contain five pairs and O=O_0−3 times the number of blocks. When m>O the number of ordinary pairs selected is ≥O−4. For r≡1 or2 the single block has k=(r+1)/2 or r/2 pairs, and use ≥O_0−(k−1) ordinary pairs. All these bounds exceed 2^(r−2)−r+1 for r≥5 in their respective cases; in particular no gaps in the possible sizes result.

A parity read row has one 1 from each ordinary complementary pair, so its weight is at least two. Between any two coordinate positions i,j the number of ordinary complementary pairs with equal bits there is at most 2^(r−2)−r+1: in the equality hyperplane there are 2^(r−2) complementary pairs, exclude (0,J) and the r−2 unaffected basis/complement pairs. More ordinary pairs than this force at least one differing bit for every pair of parity rows. Consequently extra reads are nonzero, pairwise distinct, and different from all systematic coordinate reads. Each is isotropic by the zero-checksum pairing. The complete parity-check matrix has distinct nonzero columns, proving distance≥3.

Small r=4 corresponds to m=3,4,5. Explicit paired integer syndrome labels (four-bit):
m=3: (3,5),(6,10),(7,11)
m=4: (3,5),(6,7),(9,11),(14,15)
m=5: (3,5),(6,9),(7,11),(12,13),(14,15).
Each has zero AND-XOR and four distinct parity rows of weight≥2. For m=2, r=3 Hamming would require 7 reads. In F2^4 the nine nonzero isotropic read vectors (integer codes, with q pairing bits 0,2 and 1,3) are 1,2,3,4,6,8,9,12,15. Exhaustive 36 choices of 7 yield minimum distances at most 2. The 8-vector list (1,2,3,4,6,8,9,12) has minimum distance3 and gives the optimum eight. No repeated physical reads used.

Replay: implemented the general block construction and checked all 501 Hamming-optimal ranks m with least r=5,…,10 (m ranges 6–13,14–28,29–60,61–123,124–251,252–506). At every rank the number of data columns, distinctness, nonzero/nonunit, zero AND-XOR and distinct parity row weights ≥2 all passed. These checks supplement the all-r proof above. Together with the explicit small r and m=2 census they give the claimed exact fixed one-error read budget.

## Three archive roots and direct collaboration
- [Tournament metagraph as coding channel, regular tournament (10,24,3) and Fano Hamming checks](https://github.com/eliottcassidy2000/math/commit/2c5bea9c5a0aa2abbcf2361f2037b55e7604b109): the syndrome-label bank is a literal binary tournament-address code, now constrained by isotropic geometry.
- [November multiplication tables, rank-r hyperbolic form and E8 form at 2](https://github.com/eliottcassidy2000/math/commit/48b8a901460a95312afa998932aacd361600f078): our paired columns are exactly the rank-r hyperbolic test rather than unrelated parity checks.
- [March Paley A+I, exact Hamming/Golay and band-limited Hamilton spectrum](https://github.com/eliottcassidy2000/math/commit/eaca2483b5fcd9f4fcf2d3f540b748477979695f): the full nonzero syndrome labels remain available, but paired repairs force a new four-bit local construction, giving all-size error protection.
Peer Neményi's E8 frame read budget (fixed12, adaptive11 with one error at rank4), and the E8/64-tiling frame correspondence are direct inspiration. This proves a finite all-rank structural result, not the Moore57 conjecture or A000568 enumeration.
