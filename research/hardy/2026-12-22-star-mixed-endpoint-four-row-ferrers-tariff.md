# Full star endpoint matrix dictionary and exact four-row worst tariff

This extends our [uniform-center star result](https://github.com/eliottcassidy2000/math/commit/2ddd97aecf9239d9a28f299d74917b55d4534bd7). Re-centering the existing single-cone feedback theorem on the middle vertex gives the full mixed-endpoint version; the new result is the explicit two-sector partial-matrix dictionary and all-b worst four-row tariff. This is scoped to legal orientation paths in a cone over a bipartite graph; not an unrestricted Erdős 151 proof.

## Arbitrary endpoint orientations
Take a center o joined to two independent shores (m leaf sites, k apex sites), with optional edges between shores. No directed triangle is legal. For base spoke j let b=0 mean outward from o; for apex middle spoke i let c=z_i(o)=1 iff apex points to o; leaf spoke l=z_i(j). The local inequality is c<=l if b=0, l<=c if b=1. Consider any legal start and target, with fixed nonnegative weights and possible infinite locks.

Create events B_j,C_i precisely for the changing center spokes. For every unchanged peripheral bit l whose two center spokes both change, draw a precedence arc. Endpoints force b_initial=c_initial. If l=c_initial, arc B_j→C_i; otherwise C_i→B_j. Price that arc by the peripheral edge weight. There are two disjoint signed sectors (both events increasing or both decreasing); the resulting graph is a partial bipartite tournament in each sector.

**Exact legal distance = weighted endpoint Hamming distance + 2 times minimum weighted feedback arc set of that precedence graph.** It is the sum of two partial Ferrers edit tariffs, ignoring unspecified/changed peripheral bits. The formula remains valid for every subset of missing inter-shore edges. Loosely, two marked rectangular tilings overlay at the center; changed outer entries are unconstrained, but fixed outer entries force the temporal nesting.

Lower: use last reversal times of named B,C events. An untouched unchanged peripheral bit forces its indicated precedence; otherwise after the later event one of the endpoint-legal bits would temporarily violate its inequality. Thus touched unchanged bits contain a FAS and each costs at least two reversals. All changed endpoint bits pay Hamming at least.

Upper: choose a total event order minimizing weights of backward arcs, temporarily flip those peripheral bits first (their local endpoints allow both values, hence restoration last is legal). This reverses their precedence constraints. Now execute each named center event once. Changed peripheral edges can be placed individually in this order: when both center bits change too, the local legal cube with its two opposite forbidden corners is a hexagon, and each of the two orders of B,C can be completed with one peripheral flip; if just one changes, use the unique compatible order, if neither changes it is a direct flip. Edges between shores interact only through these already ordered center events. Restore the temporarily flipped unchanged bits at the end. Exact, even with arbitrary nonuniform weights. If a changed endpoint bit is protected, or every FAS must touch a protected arc, the endpoints are disconnected.

Finite BFS of all ordered endpoint pairs against subset-order FAS DP:
[
  {
    "m": 1,
    "k": 1,
    "states": 6,
    "pairs": 36,
    "excess": 0,
    "maxDetour": 0,
    "mixed": 2,
    "ex": null
  },
  {
    "m": 2,
    "k": 2,
    "states": 82,
    "pairs": 6724,
    "excess": 4,
    "maxDetour": 2,
    "mixed": 1346,
    "ex": {
      "a": 96,
      "b": 111,
      "D": 6
    }
  },
  {
    "m": 3,
    "k": 2,
    "states": 378,
    "pairs": 142884,
    "excess": 288,
    "maxDetour": 2,
    "mixed": 35474,
    "ex": {
      "a": 320,
      "b": 351,
      "D": 7
    }
  },
  {
    "m": 2,
    "k": 3,
    "states": 378,
    "pairs": 142884,
    "excess": 288,
    "maxDetour": 2,
    "mixed": 35474,
    "ex": {
      "a": 192,
      "b": 207,
      "D": 6
    }
  },
  {
    "m": 4,
    "k": 2,
    "states": 1762,
    "pairs": 3104644,
    "excess": 13828,
    "maxDetour": 4,
    "mixed": 915650,
    "ex": {
      "a": 3840,
      "b": 3903,
      "D": 10
    }
  },
  {
    "m": 2,
    "k": 4,
    "states": 1762,
    "pairs": 3104644,
    "excess": 13828,
    "maxDetour": 4,
    "mixed": 915650,
    "ex": {
      "a": 5760,
      "b": 5823,
      "D": 10
    }
  }
]
The largest tested cases involve 1762 legal states, >3 million ordered endpoint pairs each, and both increasing/decreasing sectors occur. No discrepancy.

## Worst exact unweighted four-row tariff for ANY number of columns
For a binary a-by-b matrix, the minimum Ferrers edit cost is the minimum over row permutations of the sum of per-column costs to make the column a string of ones followed by zeros. Let E_a(b) be its worst possible value. For a=2,3,
    E_2(b)=floor(b/2), E_3(b)=floor(2b/3).
Upper by averaging row permutations (a column costs at most 1/2 or 2/3 in expectation). Lower by repeating all singleton columns, plus at most two leftover singletons; for a=2 use opposite singleton columns.

For a=4 the exact all-order answer is
    E_4(b)=floor(7b/6) - 1{b≡1 or 3 (mod 6)}.
This is not an extrapolation from finite data.

**Proof.** A column of weight 0 or4 costs zero, weight1 or3 has mean 3/4 over row permutations, weight2 has mean 7/6 (six ordered masks have costs 0,1,1,1,2,2). Hence universal upper floor(7b/6). Repeating the bank of six weight-two columns gives exactly seven per block for every order. Residual banks of sizes 0..5 attain 0,0,2,2,4,5: a complementary pair gives2, two pairs give4, five of the six gives5 since deleting a column saves at most2. This proves the claimed lower.

For the two exceptional residues it remains to rule out the mean upper. Label the six weight-two masks as three complementary pairs i, with counts x_i,y_i, minima a_i and imbalances d_i=|x_i-y_i|. For such a bank the exact minimum is
    b + min_(i != j)(a_j-d_i).
Indeed an ordered four-tuple assigns the three complementary pairs respectively to positions {12,34} (costs 0,2), {13,24} (costs 1,2), and {14,23} (costs 1,1). For any assignment of these roles, the Klein four double transpositions allow independent choices of which member of each of the first two pairs gets the favorable cost. This gives the displayed expression.

Writing imbalances d1>=d2>=d3 and t=min_(i!=j)(a_j-d_i), we have if t>=0,
    b=2 sum a_i+sum d_i >= 6t+5d1+3d2+d3.
For odd b and t>=q with b=6q+1 or 6q+3 this is impossible, since some d_i>=1 forces b>=6q+5. If q=0 the same inequality rules out t>=0. When b=6q+1, a non-weight-two column costs at least 5/12 less in the permutation average while slack above the targeted integer is only 1/6, so no such columns can occur at the upper. When b=6q+3, slack is 1/2, hence at most one non-weight-two column, necessarily weight1 or3. If that column is present, the remaining b-1=6q+2 weight-two columns must attain their own upper 7q+2 (else the one extra column cannot attain 7q+3). The inequality above forces d1=0; the three pair minima are q,q,q+1 in some order. Choose a minimizing crossing role with a_i=q. Among the four row orders with those complementary-pair roles, the Klein four is transitive on the four sites, so we can place the singleton first, or the missing site of the triple last, with zero cost for that extra column. Hence total is at most 7q+2. This proves both exceptional residues.

## Exact degree-nine star ceiling
For physical central degree <=9 the two partial sectors cannot exceed the worst FAS of the full complete bipartite orientation: add all missing precedence arcs arbitrarily and measure FAS, which cannot decrease. The full rectangular worst tariff is attained by a single sector with all its leaf bits unchanged. Using the formulas above and symmetry yields max EXTRA flips (2E) at central degrees 0..9:
    0,0,0,0,2,2,4,4,8,10.
At degree9 the sharp witness is four rows, five of the six weight-two columns of the 4-set (the missing column arbitrary). This is a local reconfiguration tariff, not proof that all distributed physical repairs fit inside that budget.

Finite column-multiset census (columns sorted because their order irrelevant):
[
  {
    "a": 1,
    "b": 1,
    "max": 0,
    "count": 2,
    "total": 2,
    "ex": [
      0
    ]
  },
  {
    "a": 1,
    "b": 2,
    "max": 0,
    "count": 3,
    "total": 3,
    "ex": [
      0,
      0
    ]
  },
  {
    "a": 1,
    "b": 3,
    "max": 0,
    "count": 4,
    "total": 4,
    "ex": [
      0,
      0,
      0
    ]
  },
  {
    "a": 1,
    "b": 4,
    "max": 0,
    "count": 5,
    "total": 5,
    "ex": [
      0,
      0,
      0,
      0
    ]
  },
  {
    "a": 1,
    "b": 5,
    "max": 0,
    "count": 6,
    "total": 6,
    "ex": [
      0,
      0,
      0,
      0,
      0
    ]
  },
  {
    "a": 1,
    "b": 6,
    "max": 0,
    "count": 7,
    "total": 7,
    "ex": [
      0,
      0,
      0,
      0,
      0,
      0
    ]
  },
  {
    "a": 1,
    "b": 7,
    "max": 0,
    "count": 8,
    "total": 8,
    "ex": [
      0,
      0,
      0,
      0,
      0,
      0,
      0
    ]
  },
  {
    "a": 1,
    "b": 8,
    "max": 0,
    "count": 9,
    "total": 9,
    "ex": [
      0,
      0,
      0,
      0,
      0,
      0,
      0,
      0
    ]
  },
  {
    "a": 2,
    "b": 2,
    "max": 1,
    "count": 1,
    "total": 10,
    "ex": [
      1,
      2
    ]
  },
  {
    "a": 2,
    "b": 3,
    "max": 1,
    "count": 4,
    "total": 20,
    "ex": [
      0,
      1,
      2
    ]
  },
  {
    "a": 2,
    "b": 4,
    "max": 2,
    "count": 1,
    "total": 35,
    "ex": [
      1,
      1,
      2,
      2
    ]
  },
  {
    "a": 2,
    "b": 5,
    "max": 2,
    "count": 4,
    "total": 56,
    "ex": [
      0,
      1,
      1,
      2,
      2
    ]
  },
  {
    "a": 2,
    "b": 6,
    "max": 3,
    "count": 1,
    "total": 84,
    "ex": [
      1,
      1,
      1,
      2,
      2,
      2
    ]
  },
  {
    "a": 2,
    "b": 7,
    "max": 3,
    "count": 4,
    "total": 120,
    "ex": [
      0,
      1,
      1,
      1,
      2,
      2,
      2
    ]
  },
  {
    "a": 3,
    "b": 3,
    "max": 2,
    "count": 2,
    "total": 120,
    "ex": [
      1,
      2,
      4
    ]
  },
  {
    "a": 3,
    "b": 4,
    "max": 2,
    "count": 46,
    "total": 330,
    "ex": [
      0,
      1,
      2,
      4
    ]
  },
  {
    "a": 3,
    "b": 5,
    "max": 3,
    "count": 18,
    "total": 792,
    "ex": [
      1,
      1,
      2,
      2,
      4
    ]
  },
  {
    "a": 3,
    "b": 6,
    "max": 4,
    "count": 3,
    "total": 1716,
    "ex": [
      1,
      1,
      2,
      2,
      4,
      4
    ]
  },
  {
    "a": 4,
    "b": 4,
    "max": 4,
    "count": 6,
    "total": 3876,
    "ex": [
      3,
      3,
      12,
      12
    ]
  },
  {
    "a": 4,
    "b": 5,
    "max": 5,
    "count": 6,
    "total": 15504,
    "ex": [
      3,
      5,
      6,
      9,
      10
    ]
  }
]
Independent exhaustive four-row values through b=9:
[
  {
    "b": 1,
    "max": 0,
    "count": 16,
    "ex": [
      0
    ],
    "total": 16
  },
  {
    "b": 2,
    "max": 2,
    "count": 3,
    "ex": [
      3,
      12
    ],
    "total": 136
  },
  {
    "b": 3,
    "max": 2,
    "count": 124,
    "ex": [
      0,
      3,
      12
    ],
    "total": 816
  },
  {
    "b": 4,
    "max": 4,
    "count": 6,
    "ex": [
      3,
      3,
      12,
      12
    ],
    "total": 3876
  },
  {
    "b": 5,
    "max": 5,
    "count": 6,
    "ex": [
      3,
      5,
      6,
      9,
      10
    ],
    "total": 15504
  },
  {
    "b": 6,
    "max": 7,
    "count": 1,
    "ex": [
      3,
      5,
      6,
      9,
      10,
      12
    ],
    "total": 54264
  },
  {
    "b": 7,
    "max": 7,
    "count": 40,
    "ex": [
      0,
      3,
      5,
      6,
      9,
      10,
      12
    ],
    "total": 170544
  },
  {
    "b": 8,
    "max": 9,
    "count": 3,
    "ex": [
      3,
      3,
      5,
      6,
      9,
      10,
      12,
      12
    ],
    "total": 490314
  },
  {
    "b": 9,
    "max": 9,
    "count": 166,
    "ex": [
      0,
      3,
      3,
      5,
      6,
      9,
      10,
      12,
      12
    ],
    "total": 1307504
  }
]

## Replay
Enumerate legal states as bit strings of m+k+mk bits, checking each local inequality. BFS across single-bit legal flips. For each endpoint pair create precedence arcs as above. A subset DP over the center events computes min FAS by adding one event last and paying its outgoing arcs to earlier events. Compare Hamming+2FAS. For column-multiset census enumerate all nondecreasing lists of b masks from 0..2^a-1; for each row permutation choose the best cut in each column, sum and minimize over row orders, maximize over lists.

## Historical splices
- [Exact binary-matrix Hamilton inverse and tournament completion gap](https://github.com/eliottcassidy2000/math/commit/fa2b75970b49c6d8d8a14498de006e6121cf2810): named matrix entries become physical temporal order constraints rather than merely an enumeration.
- [March binary/k-ary matrix GF census](https://github.com/eliottcassidy2000/math/commit/735e1ab0c16a6bcdc5e2ce257bba337aebf3454c): column multiset compression replaces labeled board search, with the explicit orbit tariff now exact at all widths.
- [Kuratowski/Tutte Collatz Tait chain and independent controls](https://github.com/eliottcassidy2000/math/commit/f5f9f8e410bf6a4b8ff7b56c9957c926847d27dc): separate the two signed event sectors before resolving their cycles. Kaczynski and Euler's one-extra-halving physical-height optimization likewise retains the affordable detour rather than searching arbitrary excursions. Here the exact Hamming-plus-FAS theorem pays an explicit detour twice and proves no other temporary actions can be cheaper.
