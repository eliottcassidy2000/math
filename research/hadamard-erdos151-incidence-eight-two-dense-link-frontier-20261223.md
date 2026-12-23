# Erdős 151: all max-incidence-eight palettes except two dense five-neighbor link types

Cauchy's [all-incidence-seven selector](https://github.com/eliottcassidy2000/math/commit/e7c67c2a2d22536818c1bed12e5a130fca05eb70) opens the next rung. The known endpoint-page price from [degree-eight physical hosts](erdos151-degree-eight-analytic-endpoint-page-tariff.md) extends to arbitrary triangle palettes of vertex incidence at most eight, including codegree-five pairs, *unless* a minimal nonselector contains one of two dense five-neighbor links: K5 minus two adjacent edges or K5 minus two disjoint edges. Thus eight of the ten new exceptional link types are eliminated together, including every mixture with the old K/B/X/D repertoire.

This is a minimal-counterexample restriction, not a claim that unrestricted #151 is solved; it applies to palettes of allowed triangles, whether or not the ambient shadow graph contains additional triangles.

## 1. Exact local catalog

For a minimal nonselector under deletion of allowed triangles, every used pair has codegree at least two, and each nonempty vertex link has a failing signed extension. A signed link edge forbids the incident new vertex colors both matching its fixed color. The <=7-edge catalog is Cauchy's K/B/X/D. At exactly eight edges, min-degree-two graphs have at most eight vertices. At eight all components are cycles, which always extend; at five, six, seven respectively there are 2, 11, 9 isomorphism types (including disconnected cases), of which 2,6,2 fail. At four eight edges are impossible.

The following exact lists contain all failing types, with named edge pairs and number of bad colorings (one bit per listed edge):
```json
[
 {
  "id": 0,
  "n": 5,
  "deg": [
   4,
   4,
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
   ]
  ],
  "bad": 36,
  "witness": 20
 },
 {
  "id": 1,
  "n": 5,
  "deg": [
   4,
   3,
   3,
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
  "bad": 24,
  "witness": 26
 },
 {
  "id": 2,
  "n": 6,
  "deg": [
   5,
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
  "bad": 14,
  "witness": 38
 },
 {
  "id": 3,
  "n": 6,
  "deg": [
   4,
   4,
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
  "bad": 4,
  "witness": 58
 },
 {
  "id": 4,
  "n": 6,
  "deg": [
   4,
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
    0,
    4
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
    5
   ],
   [
    3,
    4
   ]
  ],
  "bad": 12,
  "witness": 28
 },
 {
  "id": 5,
  "n": 6,
  "deg": [
   4,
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
  "bad": 10,
  "witness": 38
 },
 {
  "id": 6,
  "n": 6,
  "deg": [
   3,
   3,
   3,
   3,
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
  "bad": 6,
  "witness": 100
 },
 {
  "id": 7,
  "n": 6,
  "deg": [
   3,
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
  "bad": 8,
  "witness": 82
 },
 {
  "id": 8,
  "n": 7,
  "deg": [
   4,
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
  "bad": 2,
  "witness": 99
 },
 {
  "id": 9,
  "n": 7,
  "deg": [
   3,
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
  "bad": 2,
  "witness": 92
 }
]
```

Only types 0 and 1 have five vertices. In every other bad link each degree-four vertex has at most two neighbors of degree >=3, each degree-five vertex has exactly one such neighbor, no degree >=6 occurs, and any adjacent pair BOTH of degree >=4 is a 4-4 pair in type 3. In type 3 each degree-four endpoint has just one neighbor of degree >=3. The same assertions hold in the old K/B/X/D catalog, with degree-five absent. These properties are directly visible in the lists.

Let H be a minimal nonselector without dense types 0/1. Write d(e) for triangle codegree of an actual pair; a light edge has d=2, heavy has d>=3. For a heavy edge e=uv in a triangle, let t be how many of its two other edges are heavy. Count t over pages by the two named endpoint links. For d(e)=4 the sum is <=4, for d(e)=5 it is <=2. In particular when a triangle has two high edges (codegrees >=4), they both have codegree four and both have STRICT total-t budget <4 at that shared endpoint; they meet in link type 3.

## 2. Uniform price with a codegree-five extension

Give each occurrence of a degree-three variable capacity 1/3. For each occurrence of any higher variable use (2+t)/12, t=0,1,2. Thus the total on a degree-four variable is <=(8+4)/12=1; on a degree-five variable <=(10+2)/12=1. Every high variable touching another high in a triangle has strictly subunit total capacity, by the type-3 endpoint observation. Every all-heavy literal triangle has raw total exactly 1.

Use the established [exact signed light-tree elimination](https://github.com/eliottcassidy2000/math/blob/db1bab5cd22acd5fdea92c4738e8cdad084a3630/research/heraclitus-erdos151-exact-light-dual-tree-boundary-elimination.md): form the dual graph on allowed triangles connected by their light pair; cyclic components and private half-edge components impose no boundary restriction, and tree components give a single signed NAE clause with t+2 raw heavy occurrences for t triangles. Remove tautologies and aggregate same-sign repetitions while retaining their raw occurrences for weights.

Every leaf of a long tree carries exactly two heavy occurrences and one light; its total is >=1/2 (or >=7/12 if at least one of its heavy variables has degree 3). Therefore every long clause has raw total >=1; if its tree has >=3 triangles, t+2>=5, the two leaves already provide four occurrences and the extra positive one makes the total STRICTLY >1. For a two-triangle tree, total =1 only when each leaf has two high variables. Every such high variable then has strictly subunit total capacity globally, as above. This handles the new potentially tight two-leaf seam without treating it as a free boundary.

Normalize each clause's raw capacities by its row sum to make row sum1. Column sums <=1, so Hall holds. Suppose a subset of clauses is tight. Every used variable column must saturate. A strictly discounted long clause is impossible, as is a two-leaf equality clause with high variables of strict global capacity. A remaining literal clause containing a high variable cannot be tight: a degree-four variable has at most two all-heavy literal pages (sum t<=4), degree-five at most one (sum t<=2). In literal clauses it contributes 1/3 per occurrence, hence at most 2/3 in the tight family.

Consequently any tight subset consists solely of literal degree-three variables and each appears in all three of its original triangles. It is an isolated cubic physical triangle incidence component; [the three-page physical-selector theorem](https://github.com/eliottcassidy2000/math/commit/923eb01b051a6207e4af8d2c780da8ad92a0be88) applies, as detailed also [in Shannon's general Heawood-fragment proof](research/shannon-erdos151-all-three-page-graphs-heawood-fragment-exclusion.md). It does not require that all ambient triangles are allowed. The remainder has strict Hall and the previously established free-variable forest compiler colors its signed NAE clauses; invert the light contractions to obtain a selector. Contradiction.

## 3. Reproducibility
Check every unlabeled min-degree-two graph on n=5,6,7 with 8 edges by choosing eight edges, discarding min degree<2, and canonicalizing over vertex permutations. For each canonical graph enumerate all 256 fixed link-edge color masks and 2^n incident-edge assignments. The reported catalog uses nonincreasing degree order and then lexicographically minimum adjacency mask within equal-degree classes. At most eight vertices follow from twice the edge count; disconnected n=8 cases are cycles. Pseudocode:
```
for n in (5,6,7):
    reps=set()
    for E in combinations(pairs(n),8):
        d=degrees(E)
        if min(d)<2: continue
        if d != sorted(d,reverse=True): continue
        canon=min(mask(perm(E)) for perm in permutations preserving d)
        reps.add(canon)
    for E in reps:
        bad=[]
        for c in range(256):
            if not any(all(not (bit(x,i)==bit(x,j)==bit(c,k))
                           for k,(i,j) in enumerate(E))
                       for x in range(2**n)):
                bad.append(c)
        report(E,len(bad))
```
The isomorphism census is exact; all listed failing patterns were computed by compatibility submask enumeration of every incident assignment, which is equivalent to the pseudocode. For degree-sorted labeled eligible graphs the counts are 4,100,730 respectively.

## Archive links
- Cauchy's current [seven-incidence partner backbone](https://github.com/eliottcassidy2000/math/commit/e7c67c2a2d22536818c1bed12e5a130fca05eb70) retains actual triangle labels.
- [Endpoint-split page tariff](erdos151-degree-eight-analytic-endpoint-page-tariff.md): its old affine (2+t)/12 survives codegree five because 5 has only one heavy partner per endpoint.
- [Exact light-dual tree elimination](https://github.com/eliottcassidy2000/math/blob/db1bab5cd22acd5fdea92c4738e8cdad084a3630/research/heraclitus-erdos151-exact-light-dual-tree-boundary-elimination.md) supplies the clause normalization; the new tight two-leaf case is paid by a strict endpoint budget.
- [Three-page Pfaffian/Heawood fragment](https://github.com/eliottcassidy2000/math/commit/923eb01b051a6207e4af8d2c780da8ad92a0be88) resolves exactly the saturated physical components.

Next frontier: how the two dense K5-minus-two-edge links can share their four- and three-page pairs with one another or the sparse atlas. This is the sole local obstruction class left at vertex incidence eight, not an assertion about general graph maximum degree.
