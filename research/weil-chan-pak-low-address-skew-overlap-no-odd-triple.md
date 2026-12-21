# Low-address Chan–Pak skew fibers overlap, but cannot make odd triples

In the [balanced two-tape C3 carrier](https://github.com/eliottcassidy2000/math/blob/ec60b9481ee9e0fff95b7e079815ba0c46c62d2a/research/chan-pak-balanced-carrier-skew-ferrers-exact-pair-tower.md), set u=4Y+2, let d be the k-bit low address, and put D=d−rev_k(d), Q=uD+p(d). The exact height is H₀+3Q+2(d mod 2).

**The longest run is exactly two at every address, for k≥2.** Regardless of cross-skew overlap, the only residues modulo three are H₀ and H₀+2. Three consecutive odd heights use all three residues. Adjacent pairs are exactly Q in the intersection of the even-address and odd-address Q-images: the only possible orientation is H₀+3Q followed by H₀+3Q+2. In particular d=0 and d=2^k−1 realize an adjacent pair by reverse-complement. The high-address assumption of the [separated-fiber theorem](https://github.com/eliottcassidy2000/math/blob/7cf1c74dd9be8b1fd7707814ad9bab6437e00db9/research/chan-pak-skew-fiber-exact-two-count-barrier.md) is needed to add counts across fibers, not to exclude long consecutive runs. This is for fixed Y and k, not their union.

## An unbounded sequence of cross-skew collisions

For even k≥6 take d_e=2 and d_o=2^(k−2)+1. The first has (D,p)=(2−2^(k−2),2), and the second has (D,p)=(−1−2^(k−2),2^(k−3)). Indeed dropping the terminal one and using p(2^j)=2^j for j≥1 gives the last entry. At u=(2^(k−3)−2)/3 their Q values are identical: the skews differ by three and p changes by 3u. This u is positive and 2 mod 4 since the numerator is 6 mod 12, so Y=(u−2)/4 is admissible. These collisions occur at an address of order 2^k/24, not just at fixed small Y.

The even address already has an odd partner in its own fiber by reverse-complement. The different skew therefore supplies a second witness for the upper count, rather than a third consecutive count. At k=10, u=42 and Y=10 the addresses d=2 and d=257 give exact Hamilton-path heights **5,516,057 and 5,516,059** under the published carrier (trial division confirms both are prime). This is one finite twin pair, not a prime abundance claim.

## Exhaustive check of initial widths

Two addresses of different skew can collide only at u=(p(b)−p(a))/(D(a)−D(b)). Testing each such rational slope for positive integrality and reduction to 2 mod 4 gives all algebraic overlaps (including u=2, Y=0), without assuming a bound on u. The first algebraic overlap is at width six (Y=0); the first in the positive-tape carrier is at width eight. Through width ten the full list of [width, collision parameters] is:
```
[[2,[]],[3,[]],[4,[]],[5,[]],[6,[2]],[7,[2]],[8,[2,6,10,14,18,46]],[9,[2,6,10,14,18,22]],[10,[2,6,10,14,18,22,26,30,34,38,42,46,50,62,78,102,118]]]
```
This records any pair of different skew, with no requirement on address parity. The [cut-spectrum decoder](https://github.com/eliottcassidy2000/math/blob/ad9576c734932d3a2f4fad990b99244e7ca1c846/research/weil-chan-pak-balanced-skew-fibers-weighted-cut-spectrum.md) resolves the within-fiber step, and the slope is the complementary across-fiber test. The [exact modular steering](https://github.com/eliottcassidy2000/math/blob/0bfc6e1901c6428ae4ad631a5d9719ceecc3ba22/research/lagrange-chan-pak-marked-tower-all-moduli.md) varies the marked state rather than fixing H₀, so does not contradict the two-residue obstruction. The [bilateral persistent windows](https://github.com/eliottcassidy2000/math/blob/76dbda768c2dce81062146f1e911d59836532f19/research/hadamard-chan-pak-bilateral-tower-persistent-count-windows.md) use a different seed state to attain odd triples. The exact range of Chan–Pak remains open.
