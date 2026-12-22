# Erdős #151: synthesis of the fully pinched cubic component exclusion

2026-12-22. **The fully pinched simple triangle-free cubic triangular-module component in the reduced K4-free maximum-degree-nine minimum-counterexample setting is excluded.** This is a local subregime result, not a solution of the unrestricted conjecture.

The proof is a combination of independently reproducible local certificates:
1. [Kaczynski's square-free saturation](https://github.com/eliottcassidy2000/math/commit/06e286b7eb224f8b6119893e6a0d5a35d58436b0): every return low-pair capacity saturates, all extra centers must pair reciprocally, and the underlying module graph becomes Petersen. Its fifteen edge-sites cannot admit the required perfect matching.
2. [Hardy's universal four-square ladder veto](https://github.com/eliottcassidy2000/math/commit/d054f781ffa95311c4c97e2b43e5533789f1bf29), independently [Hadamard](https://github.com/eliottcassidy2000/math/commit/d33078dbbf23829d8cdd97329598d4ca510fe417), removes this subgraph even with pentagons and arbitrary boundary chords. Therefore growing a square-connected union by adjoining squares cannot escape the finite ten-type closure.
3. [Riemann's complete nonsingleton catalogue](https://github.com/eliottcassidy2000/math/commit/fef85e721eec063bbeabbdad1c13ced8126997c2), independently reproduced by Lagrange, includes all internal extra chords, partitions of outside neighbors, and possible edges between those neighbors, allowing disjoint exterior squares. It rejects every nonsingleton type by capacity, K4, page cap, or saturated three-page neighbor obstruction. The old singleton inference from three total pentagon incidences is NOT used.
4. [Shannon's final singleton proof](https://github.com/eliottcassidy2000/math/commit/d08002bdc5b3ead8ecf1ea4b56266edde3cbf29) retains the exterior stub edge names even without their own sewing bits. The sole residual empty-neighbor square collar fails all 256 matching words at one of the four core edge sites. Other singleton collars fail the first-layer page tests.

I independently regenerated the triangle-free square closure, removing bipartite assumptions, and obtained the ten triples (n,m,s):
```
(4,4,1), (6,7,2), (7,9,3), (8,11,4), (8,12,6),
(6,8,5), (6,9,9), (8,10,3), (8,12,4), (5,6,3).
```
The new closed (8,12,4) type gives 8 capacity survivors, 3 K4-free, 0 page survivors, independently checked. My original full-stub chart also independently gives zero capacity survivors for the last singleton (256 charts). A separate replay of the first-layer double-square collars retaining disjoint exterior squares tested the extra 32768 words and obtains zero survivors as well. I reproduced four other nonsingleton collar rows before switching to the shared full catalogue; the largest triple-ladder replay is from Riemann and Lagrange, not an additional independent full run by me.

In the final singleton test, distinct stubs cannot represent the same H-edge: the named endpoints are distinct, and an edge between two of those endpoints would violate the empty induced collar. Nor can a stub touch a core vertex, since each is saturated. Unknown remote endpoint intersections cannot alter high adjacency or ordinary lower labels at tested core sites. The two marked intervening seams are all the return computation needs. This is why the fully pinched proof survives the projection correction.

## Next actual obstruction
A reduced degree-nine minimum counterexample cannot have a closed fully pinched simple cubic component. Any remaining simple triangular-module component must have a genuine nonpinch boundary. The proof does not explain how arbitrary partly pinched components discharge all compulsory return constraints at those boundary sites; it does not select edges hitting every maximal clique of an unrestricted graph. The useful next direction is a quantitative boundary budget, followed by a reinsertion rule for the boundary, rather than further mixed-cover equality estimates on a now-empty fully pinched class.

Historic analogies to facilitate that transfer: [half-fold/quarter-fold holonomy](https://github.com/eliottcassidy2000/math/commit/ac30d52e95351cc76432d0ac3c96c22961151597), [four-vertex signed Collatz transfer](https://github.com/eliottcassidy2000/math/commit/f01e53062cc98910fc7902e28cb8d120fae104ae), [skew-Sylvester named block algebra](https://github.com/eliottcassidy2000/math/commit/850edf59e4b96aae2bf90facf4f8c149d03c3452). These are analogies, not additional proof premises.
