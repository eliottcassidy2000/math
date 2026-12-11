# The weighted odd-girth bound for the triangle of path bundles

The [two-apex diagonal test](https://github.com/eliottcassidy2000/math/commit/9b31f11729f296ab74c1952ca06ac5298b01a52b) gives a family that does not map to its shortest odd cycle: three hubs, each hub pair joined by two internally disjoint paths of lengths k and k+1. Nevertheless the Erdős #23 weighted bound holds throughout this family. For k≥3 the proof below works even when each path has length at least k and the two paths in each bundle have opposite parity. Put g=2k+1. With nonnegative vertex masses of total W and edge cost equal to the product of its endpoint masses, some cut leaves monochromatic cost at most W²/g². The exact k=2 example was already covered by the Andrásfai comparison in the cited note. The result does not address general Erdős #23.

## Exact cut and two disjoint mass certificates

On any path, after fixing its endpoint colors, the best cost is zero if the parity is correct and the minimum edge cost otherwise, since in the latter case any chosen single edge can be the defect. For each pair of paths let x_i be the smaller of their two minimum edge costs. Paying those three base amounts, each pair has one preferred relative color and a possible extra cost. If all three preferences are compatible they can all be realized; otherwise changing the cheapest one works. Thus the exact cut cost is
```
B=x_1+x_2+x_3+t,
```
where t≥0 is zero in the compatible case and otherwise the smallest extra cost. In each bundle select the path whose minimum cost is the larger one (break ties arbitrarily). All its edges have cost ≥x_i+t, and the other path has all costs ≥x_i.

An edge of cost ≥c has endpoint mass sum ≥2√c. A cycle of length l whose edges have lower cost bounds c_e therefore has vertex mass ≥Σ_e √c_e by adding half the endpoint sums. On the interior of any path of length at least k, an ordinary matching covers at least h=2 floor((k−1)/2) vertices, giving an interior mass bound h√c. This uses no hub mass.

For a fixed bundle i, use its entire cycle and only the interiors of the four other paths. Since its opposite-parity lengths total at least g, its selected path has length at least k, and no vertex weight is counted twice, this gives
```
W ≥ g√x_i + k(√(x_i+t)−√x_i)
       + h Σ_(j≠i) (√x_j+√(x_j+t)).
```
Alternatively use the cycle through the three selected paths and the interiors of their three alternatives:
```
W ≥ k Σ_i √(x_i+t) + h Σ_i √x_i.
```

## Only simplex corners need to be checked

The case B=0 is immediate. Otherwise scale the masses by 1/√B, so x_1+x_2+x_3+t=1. Divide this simplex into four closed regions according to a largest coordinate. In the t-largest region use the second certificate; in an x_i-largest region use the first (its x_i contribution is (g−k)√x_i+k√(x_i+t)). Each chosen lower bound is concave. The vertices of a largest-coordinate region are the vectors uniform on a nonempty support containing that coordinate: sorting the entries gives an explicit layer decomposition into such vectors. It is therefore enough to check the selected bound is at least g on these vertices.

If t is the designated largest coordinate and n of the x_i are nonzero, the bound there is
```
[3k+n((√2−1)k+h)]/√(1+n),  n=0,1,2,3.
```
If x_i is designated and n of the other two x_j are nonzero, the respective bounds with t absent or present are
```
[g+2hn]/√(1+n),
[g+(√2−1)k+2h+√2 hn]/√(2+n),  n=0,1,2.
```
They all exceed or equal g for k≥3. For k=3 substitute h=2 and g=7. For k≥4 substitute the lower h=k−2: at k=4 all ten inequalities hold, and the slopes in k of the numerators are at least twice their displayed denominators, so they persist. This proves W≥g after scaling and hence the claimed bound. A balanced odd cycle attains the bound in the exact-length family by assigning zero mass to the remaining vertices.

Exact replay evaluated four hub assignments for 700 integer vertex massings on the exact-length graphs (k=3,…,9). It independently enumerated all cuts for twelve k=3 massings and checked both the cut formula and the bound.
