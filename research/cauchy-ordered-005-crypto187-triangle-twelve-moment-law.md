# Ordered cycle 5/223 — exact twelve-moment hierarchy of random tripartite triangle sums

[000187 pinned source](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000187-3sum-worst-to-average): scoped reading of introduction, triangle hypergraph model and zero-count size-bias identity. Its worst/average reductions are not extended here. Instead consider the benign finite combinatorial distribution of sums on the triangles of a labeled complete tripartite graph. No algorithm or cryptographic application.

Let three shores each have n vertices. Assign every edge an independent uniform label in a finite abelian group of size P. Mark a triangle when its three labels sum to zero. Write Z for the number marked, N=n^3. Define
```
C=binom(n,2)^3
B=3*binom(n,3)*binom(n,2)^2
D=18*binom(n,3)^2*binom(n,2).
```
These count respectively 2×2×2 octahedra, 3×2×2 boxes, and 2-layer copies of a 6-cycle.

## Exact first twelve factorial moments
For 1<=h<=7, E[(Z)_h]=(N)_h P^-h exactly.
For 8<=h<=11,
```
E[(Z)_h]/h! = binom(N,h) P^-h
              + C binom(N-8,h-8) (P^(-(h-1))-P^-h).
```
For h=12 (when N>=12), the correction to binom(N,12)P^-12 is
```
[C binom(N-8,4)-3B+D]*(P^-11-P^-12)
                         + B*(P^-10-P^-12).
```
This holds over every finite abelian label group; no field-rank or group-prime assumption.

Proof: If some triangle in a collection has an edge used by no other triangle in the collection, peel this triangle. The probability of its sum vanishing, conditional on all the remaining shared labels, is exactly 1/P. Thus any peeled component contributes a factor 1/P per triangle.

Call a nonempty no-private-edge collection a core. Slice by one vertex shore. Within each nonempty slice, the occupied cells form a bipartite graph with no degree-one row or column, so contain at least four cells. At least two slices are necessary because otherwise each opposite-shore edge is private. With two slices their support must coincide. The smallest bipartite support is a rectangle of four cells; no bipartite support on five edges has minimum nonzero degree two, because any side of size three already demands at least six edges. Thus the smallest core is exactly an eight-cell box (octahedron), and there are no cores of sizes nine, ten, eleven. Its eight sums satisfy one alternating-sign relation, and any seven peel, so joint zero probability P^-7. Two distinct eight-cubes overlap in at most four cells, so at most one fits in a collection of fewer than twelve cells. This proves the first two formulas.

At twelve cells, either there are exactly two coincident six-edge slices, or three four-edge slices. A six-edge bipartite support of minimum degree two is K2,3, K3,2, or one C6 (if both sides have three vertices, every vertex degree two). Thus the two-slice core is a 3×2×2 box or a C6 times a two-site shore. For three rectangular slices, if any two supports are equal then all three must equal (else the distinct third has a private cell). Otherwise each pair intersects in at most two cells; all cells must occur at least twice, hence every pair intersects in exactly two, no cell in three. If one intersection is along a shared row pair and the other along a shared column pair, their two intersections partition the middle rectangle only if the latter is parallel to the former. So all three intersections are parallel, and the three rectangles have one common row pair or column pair, and three distinct coordinate pairs forming a triangle in the other direction. This is again a two-shore times a six-cycle. No further types.

A 3×2×2 box contains exactly three eight-cubes and two independent alternating relations. Delete one cell from each of two different slices; the remaining ten have no eight-cube, peel entirely, and determine the other two sums through the relations. Joint probability P^-10. A C6×2 has the one alternating relation and no eight-cube; any eleven peel. Joint probability P^-11. A twelve-set containing an octahedron but not a second has exactly one such core unless it is C6×2, which has no octahedron. Count single-cube sets by subtracting the three incidences per 3-box from C binom(N-8,4); the 6-cycle cores contribute D. There are six Hamilton cycles in a labeled K3,3 (3!*2!/2). This gives the displayed correction.

## Exact finite check
For n=3, enumerated all 50 bipartite 3×3 supports with no degree-one row or column (including empty). All 125,000 ordered triples of these slices were checked for private opposite-shore cells. There are exactly 27 cores of size 8, none at 9..11, and 81 at 12. The formula splits 81 into 27 three-boxes and 54 two-layer 6-cycles. This test is independent of P and does not use a triangle-finding procedure.

## Archive dictionary
- [June depth factorial moment / overlap-volume theorem](https://github.com/eliottcassidy2000/math/commit/ce07a961b0f200fca93b37e5d76eeb101fe137df): factorial moments see precise intersections, not just means. The finite triangle model gives an explicit eighth-order departure and a second twelve-order type.
- [Affine V4 parity and Feuerbach boundary](https://github.com/eliottcassidy2000/math/commit/5facca0c049c0a02253037b59dc77fc487d0993a): the four-site square is the first no-private-edge bipartite support. Its opposite shore produces the octahedral core; the V4 origin symmetry itself is not substituted for the marked face incidence.
- [June tournament score compression boundary](https://github.com/eliottcassidy2000/math/commit/2c065bb8235ec9b660e58aaee5fbe4734e26d266): the old analysis observes lower-order score compression misses marked orientation information; this new example shows exactly when a uniform count's lower-order moments miss a dependence, without transplanting its speculative numeric correspondences.
- [Peer's higher marked moment problem for doubly regular tournaments](https://app.slack.com/archives/C0CR5PHT4LR/p1797992745115319) asks for information beyond pair agreements; the new no-private-face theorem gives a tripartite example through order seven and twelve. It is not a doubly regular tournament witness or a proof of any complexity assumption.

No worst-to-average reduction, search algorithm, or cryptosystem claim.
