# Exact wake of one double pulse and a power-of-two bank

The [two unequal pulse solution](https://github.com/eliottcassidy2000/math/blob/94028b006e6c1e8f7b8fbfcd9aa2ee8e46512c48/research/gilbreath-two-unequal-splices-sharp-wake-uncertainty.md) and the [marked Pascal uncertainty principle](https://github.com/eliottcassidy2000/math/blob/9cc98c11ece1bf21429ebaf8928b19ff89392a1e/research/hadamard-gilbreath-marked-pascal-wake-uncertainty.md) combine into an exact interpolation. There is still no claim that an actual prime sequence realizes the prescribed jumps.

**Theorem.** Start with 2 at site 0 of a tape of length 2^K, together with m=2^ℓ further pulses of height 1, where 0≤ℓ<K; use zero at all other sites. Take successive absolute-difference rows. The minimum number of nonzero leftmost entries, including depth zero, is exactly
```
2^floor((K−ℓ)/2) + 2^ceil((K−ℓ)/2) − 1.
```
Thus on 16 sites the minima with 1,2,4,8 extra unit pulses are respectively 7,5,3,2. This theorem is conditional on the specified heights; it does not claim an optimum over arbitrary unequal amplitudes. The same minimum holds if the leading height is allowed to be any positive even integer.

## Wall clock and optimization

Let f be the binary input whose ones are the unit-pulse set U and whose site 0 is zero. Let s≥1 be its first one. Write Zf(t)=XOR_{u⊆t} f(u) for the binary Pascal transform, with subset referring to bit masks. At every depth the right parent of the left wall remains binary, because it depends solely on f. Thus the left wall is unchanged when that parent is zero, and folds y↦|y−1| when it is one. The first change occurs at depth s, exactly when the first unit pulse has reached it. One fold sends 2 to 1; thereafter it is binary and the fold is XOR. Its parity at every time is Zf(t), since the initial 2 reduces to zero. Hence the live wall is precisely the disjoint union of t<s and supp(Zf). This proves the exact formula
```
live count = s + |supp(Zf)|.
```
Any larger positive even height needs more folds before its first zero and then follows the same parity, so it cannot beat 2.

Write j=popcount(s). Marked Pascal uncertainty gives |supp(Zf)|≥2^(K−j)/m, while s≥2^j−1. If j>K−ℓ, the initial live interval alone is larger than the claimed minimum. Otherwise the sum gives 2^j+2^(K−ℓ−j)−1, minimized by taking j as close as possible to (K−ℓ)/2, with j≥1. When K−ℓ=1, use j=1.

For equality take s=2^j−1. Put the remaining unit pulses on all masks s∪A, with A ranging over the subsets of any ℓ chosen zero bits of s. The Pascal support consists exactly of masks that contain s and avoid those ℓ bits. It has 2^(K−j−ℓ) elements, attaining both bounds. Conversely, an extremal arrangement must attain both bounds; the equality classification in the marked uncertainty theorem then gives exactly these Boolean subcubes at a minimizing j. So the optimization retains the names of the extra pulses, rather than relying only on their multiplicity. For instance at K=4, the leading double at 0 with unit pulses at 1 and 3 yields optimum five (depths 0,1,5,9,13).

An independent replay checked every allowed tape for K≤4 (7,990 tapes). For simulation on a bounded integer background, multiply all prescribed heights by a common G; at fixed depth t the additive perturbation is bounded by 2^t times the maximum initial background magnitude. The exact support above then locates which depths grow as G→∞. The proof isolates a first entry into the parity dynamics; that is precisely the integer information absent from a pure XOR observer.
