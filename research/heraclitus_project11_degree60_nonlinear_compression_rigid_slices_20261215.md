# Nonlinear compression does not repair the degree-60 incidence loss

**PROVED planar rigidity, plus a finite-exact F5 census.** Let the three marked slices each be the grid F5* × F5. The genuine triples are the 420 within slices and the 20 matched transversals, as in the [degree-60 orbit classification](https://github.com/eliottcassidy2000/absolute-shtuka/blob/f080228703ee25658e738f1330022d5d76877012/sources/fermat-project11-degree60-complete-line-orbits-and-lift-spectrum.md). Allow any injective point map into AG(3,5), not necessarily affine or given by a common linear projection. If it preserves every same-slice collinear triple, then it still manufactures **at least 280 false ambient triples**. It can attain that minimum with all 440 genuine triples retained, in either parallel or nonparallel slice planes. The earlier [linear-kernel count](https://github.com/eliottcassidy2000/absolute-shtuka/blob/eb0292ccc9628f634d2cb35156a2f4f908bd04ad/notes/project11-degree60-linear-compression-exact-false-lines.md) did not allow bending the marking in this way.

## Why an arbitrary injection still has a plane per slice

In one source slice choose an intersecting vertical and horizontal line through P, with the vertical full and the horizontal missing its x=0 point. Their five and four retained points map to lines by preservation of triples. These image lines cannot coincide: there are eight distinct points in their union. They meet at the common image of P and span a plane.

For any source grid point R off the two lines, take a line through R meeting both chosen lines at two distinct retained points. To find one, exclude at most four directions: the two parallels, the direction toward P, and the direction toward the deleted point on the horizontal line. An affine plane over F5 offers six directions. The image of R therefore lies in the same plane. This argument works for q≥4.

The four full vertical lines map onto four complete lines in that target plane. Their images are pairwise disjoint by injectivity, hence parallel. The 20 slice points are thus precisely a plane with one line deleted, even for a nonlinear label map. Conversely our counting step does not need to assume anything more about the labeling within that support. Such a support always has exactly 140 collinear triples: four full lines and twenty-five four-point lines account for them. Hence the 420 already preserved are all the within-slice image triples.

## Finite-exact census of geometric supports

Normalize the first slice to z=0 minus x=0. Every plane-minus-line support can be moved to that one by an invertible affine coordinate change. There are 155 planes and 30 lines in each plane, producing 4,650 candidate supports. Of these, 415 are disjoint from the anchored first slice. Among their unordered pairs, 9,625 are disjoint from each other. A line with respective occupancies a,b,c contributes binom(a+b+c,3)−binom(a,3)−binom(b,3)−binom(c,3) cross-slice triples. Two-slice triples, forbidden by the original packet, are included in this count and independently tabulated in the replay.

| Distinct normal directions of the three planes | Minimum cross-slice triples |
|---:|---:|
| 1, all parallel | 300 |
| 2 | 450 |
| 3 | 300 |

The bound in each column counts addresses only after they have been realized as points; it allows every admissible support, not only those coming from a linear kernel. At most 20 of the cross-slice triples can be genuine, so the minimum false count is at least 280. For the anchored first support, 30 unordered parallel pairs and ten unordered three-direction pairs achieve 300. The latter are the five other planes through the missing line, with any two chosen and that same common line deleted. The [standalone Node replay](https://github.com/eliottcassidy2000/math/blob/d165f321172841489ab4fbf5cb037a5ba64c9b1c/04-computation/heraclitus_project11_degree60_nonlinear_grid_compression_replay_20261215.js) enumerates exact point bitsets and 775 affine lines, prints the complete histogram, and independently checks the two marked examples below.

## Two genuinely different realizations of equality

The parallel read sends (a,b,t) to (a,b,t) for t=0,1,2. For a nonparallel realization, send the three points with the same address (a,b) to
~~~text
(a,b,0),   (0,b,a),   (a/2,b,a/2).
~~~
The last is their midpoint and all have a≠0. The three slice maps are affine in their own labels, their planes contain the common deleted y-axis, and their directions are distinct. All genuine triples survive in both examples. The second entire map cannot be an affine projection of the original packet, since parallel source slice planes now have different image directions.

## Without requiring preservation of any local lines

There is also a weaker universal lower bound for an arbitrary injection of 60 points. An affine line with k image points satisfies 3 binom(k,3) ≥ 2 binom(k,2)−k. Each point lies on 31 affine lines and each pair on one, so summation gives at least (2 binom(60,2)−60·31)/3=560 image triples. At most 440 are genuine, leaving at least **120 false triples** even if local incidences are freely sacrificed. This last bound is not claimed optimal. Neither bound applies to the three-scalar marked decoder that deliberately uses a different rule for cross-slice incidence, and neither supplies a Witt lift or a source-selected cubic mark.
