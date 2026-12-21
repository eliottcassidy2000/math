# Sharp two-rank cutoff for functional crown slab removals

The [spare-color inversion](https://github.com/eliottcassidy2000/math/blob/87670515fd738cfd59e30d037863dd4aba0c2e2e/research/gauss-gilbreath-functional-slab-odd-spectrum.md) and the [independently obtained interval spectrum](https://github.com/eliottcassidy2000/math/blob/a7c124958e62252e8471a4919ab7ec1416100a45/research/gilbreath-crown-functional-slab-complete-torsion-spectrum.md) give a simple structural cutoff. Fix E even cycles, at least one odd cycle, and n=m−2E≥3 free colors. The maximal number of independent elements of order two (dimension of the order-two subgroup) is
```
max(floor(n/3)−1, floor(n/4)).
```
Equivalently, the first palette supporting at least r≥1 such independent directions, at rational rank deficit E and with an odd cycle, has exactly
```
2E + min(3(r+1), 4r)
```
colors. The bound is independent of odd K≥3. For E=0 noncyclic torsion first appears at eight colors. Larger targets switch from leaf-decorated triangles to bare triangles, with an exact tie for three directions.

Proof: write O for the odd-cycle count and t for the number with odd-sized whole basins. The common cyclic factor g is even iff all even-basin imbalances are even and t is even. Indeed an even imbalance forces its basin to have even size, and the terminal coefficient has the parity of the total size of the cycle basins; sink basins cancel in that parity check. If t≥2 the remaining cyclic factor is 2g and there are O−2 direct factors of order two, so the 2-rank is O−1. If t=1 then g must be odd, so again O−1. Only t=0 can reach O, and then each odd-cycle basin must have at least four vertices. With any parity profile the rank O−1 needs at least 3O vertices. Both strategies attain their bounds: use bare directed triangles, or attach one leaf to every triangle and keep the even basins bare transpositions. Leave spare colors as isolated unedited vertices. This separates the free rank cost of even cycles from the extra integral bit paid by changing the parity of every odd basin.
