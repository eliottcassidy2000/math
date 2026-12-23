# Erdős 151: a unified endpoint tariff for codegree 3 through 6, reducing the max-nine palette frontier

After the independently replicated [max-eight closure](hadamard-erdos151-all-incidence-eight-palette-selector-three-anchor-20261223.md), the apparent obstruction at incidence nine is a saturated mixture of three- and four-name clauses. In fact **the two kinds can never mix in a tight component under the same affine endpoint tariff**. This establishes a general sufficient local rule, and leaves only nine new dense/overloaded link types (plus the two previous dense links, which may have new neighbors at incidence nine). This is not unrestricted #151 or max-nine closure.

## General selector criterion

Let H be any finite palette of allowed triangles. Remove private pairs and universally extendable components of vertex links by the usual minimal-counterexample argument. Call pair e heavy if its triangle codegree is >=3, light otherwise. For heavy e let d be its codegree and t_e(T) in {0,1,2} the number of other heavy pairs in its page T.

Suppose for EVERY higher pair (d>=4),
  2d + sum_{T through e} t_e(T) <= 12.
This implies d<=6. A sufficient endpoint-local version is that the corresponding link-neighbor of degree d at each endpoint has at most 6-d neighbors of degree>=3. No maximum vertex incidence restriction is needed by the criterion.

Then H has a selector.

Proof: assign raw page capacity 1/3 to degree-three variables, and (2+t)/12 to all higher variables. Their total column budget is <=1. The established signed light dual-tree elimination projects to signed NAE clauses with positive raw occurrence costs, drops tautologies, and aggregates same-sign repeated names. Each literal all-heavy clause has raw weight1. Each leaf of a nonliteral tree has at least two heavy boundary edges and one light, giving weight >=1/2. If the tree has >=3 triangles it has >4 raw boundary occurrences, hence total >1. Equality for a two-triangle tree is possible only when all four boundary variables are higher (weight1/4 each); their four names are physically DISTINCT since two different triangles sharing a light pair cannot share any other pair. Thus all rows have raw weight>=1, so normalize rows to sum1 for Hall.

In a tight Hall family, every positive occurrence of every used variable must be present without strict discount and its total raw column budget must be exactly 1. There can be no long row of weight>1. Therefore all surviving occurrences are:
- literal all-heavy triangle pages (t=2);
- pages in exact two-triangle equality rows (t=1).
In particular **no saturated variable has a t=0 page**, which would have had two light companions and cannot belong to either type of allowed row.

For a higher variable every remaining page costs at least 1/4; hence d<=4, and d>=4 forces exactly four pages all of type t=1. It has NO literal page. Conversely a degree-three pair has no occurrence in a two-triangle equality row since all those names are higher. Thus every tight family splits into two disjoint types:
1. cubic physical literal component, every variable all three pages present. Solved by the [Heawood-fragment veto](shannon-erdos151-all-three-page-graphs-heawood-fragment-exclusion.md), independently [in our earlier proof](https://github.com/eliottcassidy2000/math/commit/923eb01b051a6207e4af8d2c780da8ad92a0be88).
2. signed 4-regular clause-variable bipartite component, all rows two genuine triangles sharing one light edge, and every variable all four pages present. Every row and column has FOUR DISTINCT incidences. This is non-Pfaffian by the existing [signed four-page determinant/permanent theorem](shannon-erdos151-four-page-light-triangles-signed-pfaffian-selector.md), which supplies a balanced cycle and selector even with induced literal signs.

Remove tight components. The remainder has strict Hall, so the usual free-unmatched-variable path compiler solves it; reverse light-tree eliminations. This proves the criterion. Notice its stronger point: the special high-high endpoints used for the max-eight proof are no longer needed, since the seemingly dangerous saturated two-leaf clauses are *automatically isolated from all cubic literals*.

## Exact incidence-nine frontier

For inclusion-minimal nonselector, not only must each link fail universal extension; **each nontrivial connected component of every link must fail**. Delete just the allowed triangles of a universally extensible link component, color the rest by minimality, and reinsert using its own incident pairs, which occur nowhere else in any allowed triangle. In incidence<=9 a failing component needs >=6 edges (the earlier catalog), and no second failing component fits. Hence every nonempty link of a minimal counterpalette is connected.

At exactly nine edges min-degree-two graph catalog (allow disconnected, then remove disconnected failures):
| vertices | degree-ordered eligible labeled graphs | isomorphism types | failing types |
|--:|--:|--:|--:|
| 5 | 1 | 1 | 1 |
| 6 | 140 | 15 | 10 |
| 7 | 1150 | 32 | 13 |
| 8 | 6890 | 16 | 3 |
| 9 | all cycles | - | 0 |

One of the 27 failing types is disconnected (bowtie plus a triangle, type24 below). Among the other 26, exactly nine violate the sufficient endpoint-local rule. The nine indices are 0,1,2,3,5,6,7,8,9. All old <=8 types except the dense pair already obey it. Thus if none of these eleven types occurs in a minimal max-nine counterpalette, the general criterion handles all other mixtures at once. This includes the nine-edge 6-page windmill (zero heavy neighbors at each endpoint) and the three-high triangle type with heavy count two each (previously a potential saturated seam).

The exact nine-edge hostile link data follow. An index with violating=true has a higher link vertex with too many heavy neighbors for the sufficient local price. This is not equivalent to failure of the global page criterion, since the opposite endpoint may refund it.

```json
[
 {
  "id": 0,
  "n": 5,
  "deg": [
   4,
   4,
   4,
   3,
   3
  ],
  "es": [
   [
    0,
    1
   ],
   [
    0,
    2
   ],
   [
    0,
    3
   ],
   [
    0,
    4
   ],
   [
    1,
    2
   ],
   [
    1,
    3
   ],
   [
    1,
    4
   ],
   [
    2,
    3
   ],
   [
    2,
    4
   ]
  ],
  "bad": 126,
  "example": 20,
  "violating": true
 },
 {
  "id": 1,
  "n": 6,
  "deg": [
   5,
   4,
   3,
   2,
   2,
   2
  ],
  "es": [
   [
    0,
    1
   ],
   [
    0,
    2
   ],
   [
    0,
    3
   ],
   [
    0,
    4
   ],
   [
    0,
    5
   ],
   [
    1,
    2
   ],
   [
    1,
    4
   ],
   [
    1,
    5
   ],
   [
    2,
    3
   ]
  ],
  "bad": 42,
  "example": 44,
  "violating": true
 },
 {
  "id": 2,
  "n": 6,
  "deg": [
   5,
   3,
   3,
   3,
   2,
   2
  ],
  "es": [
   [
    0,
    1
   ],
   [
    0,
    2
   ],
   [
    0,
    3
   ],
   [
    0,
    4
   ],
   [
    0,
    5
   ],
   [
    1,
    2
   ],
   [
    1,
    3
   ],
   [
    2,
    3
   ],
   [
    4,
    5
   ]
  ],
  "bad": 80,
  "example": 36,
  "violating": true
 },
 {
  "id": 3,
  "n": 6,
  "deg": [
   5,
   3,
   3,
   3,
   2,
   2
  ],
  "es": [
   [
    0,
    1
   ],
   [
    0,
    2
   ],
   [
    0,
    3
   ],
   [
    0,
    4
   ],
   [
    0,
    5
   ],
   [
    1,
    3
   ],
   [
    1,
    5
   ],
   [
    2,
    3
   ],
   [
    2,
    4
   ]
  ],
  "bad": 52,
  "example": 42,
  "violating": true
 },
 {
  "id": 4,
  "n": 6,
  "deg": [
   4,
   4,
   4,
   2,
   2,
   2
  ],
  "es": [
   [
    0,
    1
   ],
   [
    0,
    2
   ],
   [
    0,
    4
   ],
   [
    0,
    5
   ],
   [
    1,
    2
   ],
   [
    1,
    3
   ],
   [
    1,
    5
   ],
   [
    2,
    3
   ],
   [
    2,
    4
   ]
  ],
  "bad": 60,
  "example": 28,
  "violating": false
 },
 {
  "id": 5,
  "n": 6,
  "deg": [
   4,
   4,
   3,
   3,
   2,
   2
  ],
  "es": [
   [
    0,
    1
   ],
   [
    0,
    2
   ],
   [
    0,
    3
   ],
   [
    0,
    5
   ],
   [
    1,
    2
   ],
   [
    1,
    3
   ],
   [
    1,
    4
   ],
   [
    2,
    3
   ],
   [
    4,
    5
   ]
  ],
  "bad": 54,
  "example": 20,
  "violating": true
 },
 {
  "id": 6,
  "n": 6,
  "deg": [
   4,
   4,
   3,
   3,
   2,
   2
  ],
  "es": [
   [
    0,
    1
   ],
   [
    0,
    2
   ],
   [
    0,
    3
   ],
   [
    0,
    5
   ],
   [
    1,
    2
   ],
   [
    1,
    3
   ],
   [
    1,
    4
   ],
   [
    2,
    5
   ],
   [
    3,
    4
   ]
  ],
  "bad": 50,
  "example": 28,
  "violating": true
 },
 {
  "id": 7,
  "n": 6,
  "deg": [
   4,
   4,
   3,
   3,
   2,
   2
  ],
  "es": [
   [
    0,
    1
   ],
   [
    0,
    3
   ],
   [
    0,
    4
   ],
   [
    0,
    5
   ],
   [
    1,
    2
   ],
   [
    1,
    3
   ],
   [
    1,
    5
   ],
   [
    2,
    3
   ],
   [
    2,
    4
   ]
  ],
  "bad": 30,
  "example": 56,
  "violating": true
 },
 {
  "id": 8,
  "n": 6,
  "deg": [
   4,
   3,
   3,
   3,
   3,
   2
  ],
  "es": [
   [
    0,
    1
   ],
   [
    0,
    2
   ],
   [
    0,
    3
   ],
   [
    0,
    4
   ],
   [
    1,
    4
   ],
   [
    1,
    5
   ],
   [
    2,
    3
   ],
   [
    2,
    5
   ],
   [
    3,
    4
   ]
  ],
  "bad": 36,
  "example": 22,
  "violating": true
 },
 {
  "id": 9,
  "n": 6,
  "deg": [
   4,
   3,
   3,
   3,
   3,
   2
  ],
  "es": [
   [
    0,
    1
   ],
   [
    0,
    3
   ],
   [
    0,
    4
   ],
   [
    0,
    5
   ],
   [
    1,
    2
   ],
   [
    1,
    5
   ],
   [
    2,
    3
   ],
   [
    2,
    4
   ],
   [
    3,
    4
   ]
  ],
  "bad": 36,
  "example": 38,
  "violating": true
 },
 {
  "id": 10,
  "n": 6,
  "deg": [
   3,
   3,
   3,
   3,
   3,
   3
  ],
  "es": [
   [
    0,
    3
   ],
   [
    0,
    4
   ],
   [
    0,
    5
   ],
   [
    1,
    2
   ],
   [
    1,
    4
   ],
   [
    1,
    5
   ],
   [
    2,
    3
   ],
   [
    2,
    5
   ],
   [
    3,
    4
   ]
  ],
  "bad": 26,
  "example": 84,
  "violating": false
 },
 {
  "id": 11,
  "n": 7,
  "deg": [
   6,
   2,
   2,
   2,
   2,
   2,
   2
  ],
  "es": [
   [
    0,
    1
   ],
   [
    0,
    2
   ],
   [
    0,
    3
   ],
   [
    0,
    4
   ],
   [
    0,
    5
   ],
   [
    0,
    6
   ],
   [
    1,
    6
   ],
   [
    2,
    5
   ],
   [
    3,
    4
   ]
  ],
  "bad": 42,
  "example": 76,
  "violating": false
 },
 {
  "id": 12,
  "n": 7,
  "deg": [
   5,
   3,
   2,
   2,
   2,
   2,
   2
  ],
  "es": [
   [
    0,
    1
   ],
   [
    0,
    3
   ],
   [
    0,
    4
   ],
   [
    0,
    5
   ],
   [
    0,
    6
   ],
   [
    1,
    2
   ],
   [
    1,
    6
   ],
   [
    2,
    5
   ],
   [
    3,
    4
   ]
  ],
  "bad": 18,
  "example": 70,
  "violating": false
 },
 {
  "id": 13,
  "n": 7,
  "deg": [
   4,
   4,
   2,
   2,
   2,
   2,
   2
  ],
  "es": [
   [
    0,
    1
   ],
   [
    0,
    2
   ],
   [
    0,
    5
   ],
   [
    0,
    6
   ],
   [
    1,
    3
   ],
   [
    1,
    4
   ],
   [
    1,
    6
   ],
   [
    2,
    5
   ],
   [
    3,
    4
   ]
  ],
  "bad": 36,
  "example": 54,
  "violating": false
 },
 {
  "id": 14,
  "n": 7,
  "deg": [
   4,
   3,
   3,
   2,
   2,
   2,
   2
  ],
  "es": [
   [
    0,
    1
   ],
   [
    0,
    2
   ],
   [
    0,
    5
   ],
   [
    0,
    6
   ],
   [
    1,
    2
   ],
   [
    1,
    6
   ],
   [
    2,
    4
   ],
   [
    3,
    4
   ],
   [
    3,
    5
   ]
  ],
  "bad": 6,
  "example": 156,
  "violating": false
 },
 {
  "id": 15,
  "n": 7,
  "deg": [
   4,
   3,
   3,
   2,
   2,
   2,
   2
  ],
  "es": [
   [
    0,
    1
   ],
   [
    0,
    2
   ],
   [
    0,
    4
   ],
   [
    0,
    5
   ],
   [
    1,
    2
   ],
   [
    1,
    6
   ],
   [
    2,
    3
   ],
   [
    3,
    6
   ],
   [
    4,
    5
   ]
  ],
  "bad": 18,
  "example": 28,
  "violating": false
 },
 {
  "id": 16,
  "n": 7,
  "deg": [
   4,
   3,
   3,
   2,
   2,
   2,
   2
  ],
  "es": [
   [
    0,
    1
   ],
   [
    0,
    2
   ],
   [
    0,
    5
   ],
   [
    0,
    6
   ],
   [
    1,
    5
   ],
   [
    1,
    6
   ],
   [
    2,
    3
   ],
   [
    2,
    4
   ],
   [
    3,
    4
   ]
  ],
  "bad": 14,
  "example": 197,
  "violating": false
 },
 {
  "id": 17,
  "n": 7,
  "deg": [
   4,
   3,
   3,
   2,
   2,
   2,
   2
  ],
  "es": [
   [
    0,
    1
   ],
   [
    0,
    2
   ],
   [
    0,
    5
   ],
   [
    0,
    6
   ],
   [
    1,
    4
   ],
   [
    1,
    6
   ],
   [
    2,
    3
   ],
   [
    2,
    5
   ],
   [
    3,
    4
   ]
  ],
  "bad": 18,
  "example": 38,
  "violating": false
 },
 {
  "id": 18,
  "n": 7,
  "deg": [
   4,
   3,
   3,
   2,
   2,
   2,
   2
  ],
  "es": [
   [
    0,
    2
   ],
   [
    0,
    4
   ],
   [
    0,
    5
   ],
   [
    0,
    6
   ],
   [
    1,
    2
   ],
   [
    1,
    3
   ],
   [
    1,
    6
   ],
   [
    2,
    5
   ],
   [
    3,
    4
   ]
  ],
  "bad": 6,
  "example": 170,
  "violating": false
 },
 {
  "id": 19,
  "n": 7,
  "deg": [
   4,
   3,
   3,
   2,
   2,
   2,
   2
  ],
  "es": [
   [
    0,
    2
   ],
   [
    0,
    3
   ],
   [
    0,
    4
   ],
   [
    0,
    6
   ],
   [
    1,
    2
   ],
   [
    1,
    5
   ],
   [
    1,
    6
   ],
   [
    2,
    5
   ],
   [
    3,
    4
   ]
  ],
  "bad": 12,
  "example": 150,
  "violating": false
 },
 {
  "id": 20,
  "n": 7,
  "deg": [
   3,
   3,
   3,
   3,
   2,
   2,
   2
  ],
  "es": [
   [
    0,
    1
   ],
   [
    0,
    2
   ],
   [
    0,
    3
   ],
   [
    1,
    2
   ],
   [
    1,
    3
   ],
   [
    2,
    3
   ],
   [
    4,
    5
   ],
   [
    4,
    6
   ],
   [
    5,
    6
   ]
  ],
  "bad": 48,
  "example": 12,
  "violating": false
 },
 {
  "id": 21,
  "n": 7,
  "deg": [
   3,
   3,
   3,
   3,
   2,
   2,
   2
  ],
  "es": [
   [
    0,
    1
   ],
   [
    0,
    3
   ],
   [
    0,
    6
   ],
   [
    1,
    3
   ],
   [
    1,
    6
   ],
   [
    2,
    3
   ],
   [
    2,
    4
   ],
   [
    2,
    5
   ],
   [
    4,
    5
   ]
  ],
  "bad": 12,
  "example": 202,
  "violating": false
 },
 {
  "id": 22,
  "n": 7,
  "deg": [
   3,
   3,
   3,
   3,
   2,
   2,
   2
  ],
  "es": [
   [
    0,
    4
   ],
   [
    0,
    5
   ],
   [
    0,
    6
   ],
   [
    1,
    2
   ],
   [
    1,
    3
   ],
   [
    1,
    6
   ],
   [
    2,
    3
   ],
   [
    2,
    5
   ],
   [
    3,
    4
   ]
  ],
  "bad": 6,
  "example": 99,
  "violating": false
 },
 {
  "id": 23,
  "n": 7,
  "deg": [
   3,
   3,
   3,
   3,
   2,
   2,
   2
  ],
  "es": [
   [
    0,
    2
   ],
   [
    0,
    5
   ],
   [
    0,
    6
   ],
   [
    1,
    3
   ],
   [
    1,
    4
   ],
   [
    1,
    6
   ],
   [
    2,
    3
   ],
   [
    2,
    5
   ],
   [
    3,
    4
   ]
  ],
  "bad": 12,
  "example": 82,
  "violating": false
 },
 {
  "id": 24,
  "n": 8,
  "deg": [
   4,
   2,
   2,
   2,
   2,
   2,
   2,
   2
  ],
  "es": [
   [
    0,
    1
   ],
   [
    0,
    2
   ],
   [
    0,
    6
   ],
   [
    0,
    7
   ],
   [
    1,
    7
   ],
   [
    2,
    6
   ],
   [
    3,
    4
   ],
   [
    3,
    5
   ],
   [
    4,
    5
   ]
  ],
  "bad": 16,
  "example": 22,
  "violating": false
 },
 {
  "id": 25,
  "n": 8,
  "deg": [
   3,
   3,
   2,
   2,
   2,
   2,
   2,
   2
  ],
  "es": [
   [
    0,
    1
   ],
   [
    0,
    6
   ],
   [
    0,
    7
   ],
   [
    1,
    4
   ],
   [
    1,
    5
   ],
   [
    2,
    3
   ],
   [
    2,
    7
   ],
   [
    3,
    6
   ],
   [
    4,
    5
   ]
  ],
  "bad": 2,
  "example": 62,
  "violating": false
 },
 {
  "id": 26,
  "n": 8,
  "deg": [
   3,
   3,
   2,
   2,
   2,
   2,
   2,
   2
  ],
  "es": [
   [
    0,
    3
   ],
   [
    0,
    6
   ],
   [
    0,
    7
   ],
   [
    1,
    2
   ],
   [
    1,
    4
   ],
   [
    1,
    5
   ],
   [
    2,
    7
   ],
   [
    3,
    6
   ],
   [
    4,
    5
   ]
  ],
  "bad": 2,
  "example": 115,
  "violating": false
 }
]
```

Replay method: enumerate nonincreasing degree sequences with entries >=2 and sum18; recursively choose each row's later neighbors and decrement remaining degrees, reject negative/infeasible remainder. Canonicalize by permutations of equal degree classes and choose minimum binary adjacency mask. Enumerate 2^n incident-vertex assignments and mark every compatible fixed edge mask among 512 using forced-bit submask expansion (as in the preceding eight-edge catalog). The table reports exact counts, not a random sample. At nine vertices all degrees are two, hence cycles are universally extensible; disconnected bad type24 is excluded by the component argument.

## Archive connections
- [Endpoint-split raw page tariff](erdos151-degree-eight-analytic-endpoint-page-tariff.md): the same (2+t)/12 price extends right through six-page windmills.
- [Signed Pfaffian four-page theorem](shannon-erdos151-four-page-light-triangles-signed-pfaffian-selector.md): pay the genuinely tight two-triangle seam with a non-Pfaffian 4-regular component, rather than discarding those rows.
- [Exact light-dual tree boundary elimination](https://github.com/eliottcassidy2000/math/blob/db1bab5cd22acd5fdea92c4738e8cdad084a3630/research/heraclitus-erdos151-exact-light-dual-tree-boundary-elimination.md): keep all raw occurrences until strict/tight Hall is decided.
- [Three-anchor proof of max-eight](hadamard-erdos151-all-incidence-eight-palette-selector-three-anchor-20261223.md) supplies the next approach to the eleven local obstructions: actual selected vertex deletion and joint exterior repair.
