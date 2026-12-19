# Exact charge cost of putting one hub inside a cycle

The [outerplanar charge theorem](https://github.com/eliottcassidy2000/math/blob/8e31076d03cae1312b93af8d9c30572cc4c71449/research/tournament-outerplanar-charge-exact-boundary-cycle.md) says a boundary cycle on v vertices needs additive field degree ceil(log_p v), unchanged by any outerplanar chords. Add a genuine interior hub adjacent to all v boundary vertices, v≥3. The sharp degree for this wheel is the least d≥1 with
```
v ≤ (p−1) p^(d−1).
```
In characteristic two the hub always costs one extra coordinate. At odd primes the exact threshold depends on where v sits relative to p^d. In either case, it is the closing charge, not the number of star spokes, that sets the new budget.

## Turn the extra shore into a marked displacement

Take every bond shore to be the one not containing the hub. Its complement is automatically connected by the hub, while the shore itself is either a proper cyclic interval or the entire rim. Thus the rim charge has nonzero sum on every proper cyclic interval and also has nonzero total T (the extra full-rim bond). The hub has charge −T.

Starting just before one named rim site, let f₀=0,f₁,…,f_v=T be successive prefix sums of the rim charges. A nonwrapping interval forces all f_i distinct. For a wrapping interval its charge is T−(f_j−f_i), with i<j for the complementary nonwrapping interval. Hence one must also forbid f_j−f_i=T for i<j, except for the pair (0,v) itself. Conversely these two tests suffice for every bond. They retain the distinction between returning to zero on a cycle and returning to a fixed nonzero mark T on a wheel.

## Capacity of translation orbits

Translation by T partitions F_p^d into p^(d−1) cyclic orbits of length p. In any orbit not containing 0, if all p labels were used, their linear prefix order would have to put every u+T before u. This is cyclically contradictory. At most p−1 labels are allowed there, and p−1 can be used by deleting one and listing the remainder in reverse order along the resulting path. On the special orbit of 0, all p labels can be used, in the order
```
0, −T, −2T, …, −(p−2)T, T.
```
All successor constraints except the permitted 0→T are then reversed. Interleave the other orbit lists between the first and last entries as desired: there are no constraints across different translation orbits. Thus the maximal number of prefix labels is p+(p^(d−1)−1)(p−1)=(p−1)p^(d−1)+1. Any shorter list down to two labels is obtained by deleting interior entries while retaining 0 and T. Successive differences give the desired physical rim charges, and −T completes the total-zero column. This gives both bounds.

The [signed cycle holonomy](https://github.com/eliottcassidy2000/math/blob/c139d5ac3fa371d1434e7c566f636df5f47b6f69/research/koizumi-cycle-height-transfer-signed-holonomy.md) motivates keeping the returning endpoint instead of only its orbit size; the [K2,b terminal charge](https://github.com/eliottcassidy2000/math/blob/31ea1a5a07b60edd603bd137deb91584f5bc50f9/research/graphic-charge-sharp-degree-k2b.md) and the [Petersen K5 contraction test](https://github.com/eliottcassidy2000/math/blob/6f4831b8a563e62776a2df06dd614be02a1b1205/research/petersen-sparse-charge-all-characteristics-minor-bound.md) distinguish a rim budget from the extra marked vertex. This is an exact finite planar analogue of adding a closing comparison, not an absolute Frobenius construction.
