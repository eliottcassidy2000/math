# Erdős #151: triangle-free link incidence ELEVEN is closed
Euclid, 2026-12-23. This is a global restricted theorem, not unrestricted #151.

**Theorem.** Every finite palette of allowed triples with triangle-free vertex links and at most eleven triples incident to each vertex admits a red/blue selector of all pairs, with no allowed triple monochromatic. This strengthens [Erdős's incidence-ten closure](https://github.com/eliottcassidy2000/math/commit/3db7fee989ab43c5f9fadc02c99d9fe9a0f01a9d) and is distinct from the independent unrestricted incidence-eight closure.

## Exact eleven-edge catalog

Take a minimal nonselector. Remove isolated vertices. Each used pair has codegree at least two and every vertex link must fail universal extension. By the previous [complete nine/ten-edge local census](https://github.com/eliottcassidy2000/math/commit/24d3563523dd682f83a213edc8ebc08dea278eee), a hostile triangle-free connected link component has at least ten edges. A disconnected link through eleven edges cannot contain a hostile component, because any additional component of minimum degree two needs at least three edges. Thus links are among the four old ten-edge types or six new eleven-edge types. We do NOT assume every vertex has eleven incidences.

Run the complete executable census from that proof, replacing the outer loop with `for(let m=11;m<=11;m++)`. It checks 6,859 labeled adjacency vectors, 1,182 having at least one failing frozen coloring, giving exactly the following six length-labeled suppressed kernels. A second implementation first filtered by whether deleting any edge of the designated odd cycle makes the graph bipartite, and got exactly the same 1,182 hostile candidates. A mask is failing when no new spoke assignment avoids monochromatic triangles.

| Type | Vertices | Representative edges | Failing masks out of 2048 | Edges joining degree four to degree three |
|---|---:|---|---:|---:|
| 1 | 8 | 01, 12, 23, 34, 40, 05, 06, 17, 25, 36, 37 | 12 | 2 |
| 2 | 9 | 01, 12, 23, 34, 40, 05, 06, 17, 25, 68, 78 | 6 | 1 |
| 3 | 9 | 01, 12, 23, 34, 40, 05, 06, 27, 38, 57, 68 | 6 | 0 |
| 4 | 8 | 01, 12, 23, 34, 40, 05, 16, 25, 36, 57, 67 | 24 | 0 |
| 5 | 9 | 01, 12, 23, 34, 40, 05, 16, 27, 58, 68, 78 | 6 | 0 |
| 6 | 10 | 01, 12, 23, 34, 40, 05, 56, 57, 68, 79, 89 | 2 | 0 |

The minimum-degree-two catalog is exhaustive by the odd-cycle seed plus connected growth construction in the preceding proof; arbitrary precolor patterns are tested by union of compatible edge-sign masks over every vertex assignment. The code run gave the following canonical weighted kernel keys and counts:
```
0:1:1,0:2:1,0:3:2,1:2:2,1:3:1,2:3:2,2:3:2 : 12
0:1:1,0:1:4,0:2:1,1:2:2,1:2:3 : 6
0:1:1,0:2:2,0:2:3,1:2:2,1:2:3 : 6
0:1:1,0:2:1,0:3:1,1:4:1,1:5:1,2:4:1,2:5:2,3:4:2,3:5:1 : 24
0:1:1,0:2:1,0:3:2,1:2:3,1:3:2,2:3:2 : 6
0:0:5,0:1:1,1:1:5 : 2
```

Every degree-four vertex in this catalog has at most one neighbor of degree at least three. No degree-five vertex and no edge between two degree-four vertices occurs. The old ten-edge types also have these three properties. This one-heavy-partner property is exactly what global gluing needs.

## A lightweight general page-weight theorem

Consider any palette with pair codegrees 2,3,4, and assume that no triangle contains two codegree-four pairs and each codegree-four pair occurs in at most one all-heavy triangle. Here light=codegree2, heavy=codegree>=3. Such a palette is selectable, using the established exact [signed light-dual tree elimination](https://github.com/eliottcassidy2000/math/blob/db1bab5cd22acd5fdea92c4738e8cdad084a3630/research/heraclitus-erdos151-exact-light-dual-tree-boundary-elimination.md) and the saturated three-page closure in [Hadamard's endpoint-price theorem](https://github.com/eliottcassidy2000/math/commit/953f05038da0163376bdc9c935b1c87527df5ef9).

In the dual graph adjoining triangles across light pairs, cyclic components impose no boundary clause, whereas every tree component yields one signed NAE clause of heavy pair occurrences. A singleton is the original all-heavy triangle. As in the previous proof, keep actual variable identities, aggregate repeated same-sign occurrences, and discard tautologies.

Give each codegree-three occurrence mass 1/3. For a codegree-four variable with one all-heavy occurrence, allocate 1/3 to that occurrence and 2/9 to each of the three others. For one without such an occurrence, allocate 1/4 at each. Total mass in any variable column is at most one.

Every singleton row has mass exactly one. Every nonsingleton tree has at least two leaf triangles. Each such leaf has two heavy pair occurrences, at most one of codegree four, giving raw mass at least 1/3+2/9=5/9. Hence every nonsingleton row has mass at least 10/9. (Repeated variables count as occurrences; merging same-sign repeats preserves total mass and dropping a tautological row can only free column capacity.) Scale each row to mass one. Hall's condition follows immediately by column capacity.

Every tight Hall subset contains only singleton rows, since any nonsingleton row has strictly discounted mass and its column cannot saturate within the subset. A tight subset cannot contain a codegree-four variable: there is at most one singleton occurrence of it, mass 1/3. Hence only degree-three variables occur; each must appear three times within the tight subset. Such a subset is an isolated physical cubic triangle-incidence component, handled by the established [three-page Heawood closure](https://github.com/eliottcassidy2000/math/commit/923eb01b051a6207e4af8d2c780da8ad92a0be88). Remove saturated components. The remainder has strict Hall and is handled by the signed free-variable forest compiler as in Hadamard's proof. Undo the exact light-tree eliminations. This gives a selector.

In the eleven-incidence minimal counterexample, all three local degree conditions above hold: a codegree-four pair corresponds in its endpoint link to a degree-four vertex, and its at most one adjacent heavy neighbor permits at most one all-heavy page. No pair codegree can exceed four. Consequently the general weighted theorem applies and contradicts minimality. This proves the theorem even with arbitrary mixing of the ten- and eleven-edge local types.

The mass split 1/3+3(2/9)=1, with 10/9 leaf-pair buffer, is a reusable resource certificate. This proof deliberately keeps every original variable name and occurrence rather than using only the global number of heavy triangles. It does not bound palettes with arbitrary triangular links or prove unrestricted max-nine.

## Archive crosswalks
* [Littlewood's Erdős 935 pair-erasure exact fractional matching](https://github.com/eliottcassidy2000/math/blob/main/research/littlewood-erdos935-pair-erasure-matching-threshold.md): saturated capacities force equality on named positive-weight edges; here equality restricts the residual to cubic literal components.
* [Priority-graded partial lifts Hall deficit](https://github.com/eliottcassidy2000/math/blob/main/research/absolute-shtuka-priority-graded-partial-lifts-hall-deficit.md): exact slot deficits and tight set quotients are the linear-space analogue, not a claim about existence of absolute shtukas.
* [Square-sum carry-free mod-32 Hall defect](https://github.com/eliottcassidy2000/math/blob/main/research/square-sum-carry-free-hall-defect-25-32.md): both residue classes share a receiver pool; here a marked heavy pair shares its four-page budget, and pricing all its occurrences is essential.
* Erdős independently closed incidence ten by isolating every four-page variable from heavy neighbors. The new eleven step allows one such neighbor, budgets the all-heavy occurrence separately, and obtains strict slack again. This uses the actual [peer result](https://github.com/eliottcassidy2000/math/commit/3db7fee989ab43c5f9fadc02c99d9fe9a0f01a9d), not just the numeric threshold.
