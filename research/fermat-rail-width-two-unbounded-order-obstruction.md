# An unbounded rail Helly obstruction already at width two

In the [marked monotone rail model](https://github.com/eliottcassidy2000/math/blob/512a42f4935b26a06b6c8bccac35c226fda11008/research/fermat-one-switch-rail-interval-gluing-and-cut-helly.md) the one-minority-step strip has Helly number two. Just two minority steps permit arbitrarily large minimal obstructions, already with a very simple cut, no need to increase the narrow dimension.

On sites (i,j), 0≤i≤2 and 0≤j≤b, b≥2, take the rejected set
```
{(0,b)} ∪ {(1,j): 0≤j<b}.
```
Every monotone path from (0,0) to (2,b) must leave column zero. If it does so before j=b, it crosses one rejected site in column one; if not, it touches (0,b). Each blocked site has a private path: to (1,j) stay in column zero up to height j, cross twice at that height, and finish in column two. To (0,b) go all the way up before crossing twice. Those paths contain exactly the indicated rejected site and no other. Therefore the b+1-site cut is inclusion-minimal. Making one chart reject only one of these sites proves an obstruction of size b+1 in which every proper subfamily shares an order. This is distinct from a middle antidiagonal obstruction, which is bounded by three in this strip.

For the [prime square bank supporting all local masks](https://github.com/eliottcassidy2000/math/blob/18ff66a316a36fcf26ebcbe31c7ebbf18ff4f3ff/research/heraclitus_mixed_rail_all_orderings_square_density_20261215.md), choose b+1 sufficiently large distinct good primes and at each prescribe its chart to reject precisely one marked site of the cut. The source's fixed-rectangle pattern estimate supplies actual residues with that mask. CRT puts them on one common parameter; if a fixed independent modulus is needed for integral rail launching, choose the primes outside it and add the desired launch congruence independently. This is an obstruction to one common order in local residue charts, not a witness of actual integer squares or an exact upper bound on the largest minimal cut.
