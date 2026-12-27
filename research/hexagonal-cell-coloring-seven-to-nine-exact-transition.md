# Monochromatic regular hexagons need 12, 9, then 7 colors

**Proved for three open intervals of circumradius.** Tile by regular hexagons of circumradius (r), and require each cell to have one color (boundary ownership arbitrary). The exact minimum is
```
12  for  1/√13 < r < 1/√12
 9  for  1/√12 < r < 1/√7
 7  for  1/√7  < r < 1/2.
```
This extends [Gauss's monochromatic-cell theorem](https://github.com/eliottcassidy2000/each-problem/commit/dd0421ce2798e7eff5ebc073993671727899b943), not the unrestricted chromatic number of the plane. At transition radii the proof does not settle boundary ownership.

## Exact conflict shells

Use basis vectors (u=(√3,0)), (v=(√3/2,3/2)) before scaling by (r), with squared norm index (Q(a,b)=a²+ab+b²). Let (H) be the closed hexagon of circumradius one. For a pair of cells with unscaled center difference (w), its set of closed displacement vectors is (w+2H), and the interior version uses the interior of (2H). Consequently strict inclusion of (1/r) between the minimum and maximum norms gives a unit pair in the interiors. Strict exclusion from the closed interval rules out any boundary issue. A single closed cell has diameter (2r<1).

The shells of positive index below 12 are 1,3,4,7,9; this follows from (Q=(a+b/2)^2+3b^2/4) and symmetry. All higher shells have center distance at least (6r); all points in such a pair are separated by at least (4r>1).

* At index 1, symmetry gives (w=u). The minimum is zero and the maximum is √13: check the six vertices of (w+2H), with maxima at (w+(√3,±1)).
* At indices 3 and 4, the disk of radius √3 in (2H) gives minimum at most (√{3Q}-√3) and maximum at least (√{3Q}+√3). These strictly straddle (1/r) throughout all three intervals.
* At index 7, the vectors are the dihedral orbit of (2u+v=(5√3/2,3/2)). Its closest point in (2H) is ((√3,1)): the difference has nonpositive dot product with both incident edge directions, hence is in the outward normal cone. The minimum displacement length is √7. The maximum is at least √21, already greater than (1/r).
* At index 9, the vectors are the rotations of (3u). The supporting side of (2H) has (x=√3) and contains ((√3,0)), so the minimum is (2√3=√12). The maximum is at least (3√3>1/r).

Thus the conflict shell sets are exactly ({1,3,4,7,9}), ({1,3,4,7}), and ({1,3,4}), in increasing radius order.

## Matching cliques and colorings

Write (ζ=e^{πi/3}). In the three respective regimes color the center lattice by cosets modulo (2(1+ζ)), (3), and (2+ζ) in (mathbb Z[ζ]). Their indices and smallest nonzero norm indices are 12, 9, and 7, respectively: multiplication by a generator scales the norm, and its lattice determinant is its norm. No same-color pair belongs to a conflict shell.

For the last regime the ordinary flower is a seven-clique. For the middle regime a nine-clique has center coordinates
```
(0,0), (3,-1), (3,-2), (2,1), (2,0), (2,-1), (1,1), (1,0), (1,-1).
```
Its 36 pair indices have counts 15,9,6,6 in shells 1,3,4,7. For the first regime add ((3,0),(2,-2),(0,1)); all 66 pair indices are at most 9. The witness is purely finite, so aperiodic assignments cannot improve on the periodic upper bounds. These are conflicts between monochromatic cells, not a pointwise plane clique: each pair of cells can use different points for its witness.

## Archive connections

* [S686 lattice norm scans](https://github.com/eliottcassidy2000/math/blob/1fdfc0fb70466ed3105d238e414af7d1c3c9a91c/04-computation/lattice_unit_distance_chromatic_s686.py) select a single center norm and find finite lower-bound patches. Cells broaden a single-norm test to a union of exact shells.
* [S682 coloring atlas](https://github.com/eliottcassidy2000/math/blob/1fdfc0fb70466ed3105d238e414af7d1c3c9a91c/07-reflections/coloring-tutte-atlas-s682.md) separates the carrier from the proper-coloring predicate. Here contraction to cells keeps existential unit edges but changes the chromatic problem.
* [The 30-degree bisector carrier](https://github.com/eliottcassidy2000/math/blob/1fdfc0fb70466ed3105d238e414af7d1c3c9a91c/04-computation/unit_distance_zeta12_bisector_monad.py) keeps literal geometric adjacency distinct from a plausible lattice connection. The normal cone, not shell cardinality, gives the √7 threshold here.
