# Exact integer three-face cube budget via paired Ferrers profiles

Cycle 000162 (203/223). Read [source README](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000162-ram-time-in-less-space) and opening tex/idea.tex on partitioning a history; the pure three-face rectangular box motif is used here. No memory-hard or applied simulation method is developed.

For a finite S subset Z³ impose face budgets |pi_xy S|<=A, |pi_xz S|<=B, |pi_yz S|<=C, positive integers. Let V(A,B,C) be the largest number of cells. Then the exact finite optimum is

    V(A,B,C)=max_(lambda partition B, mu partition C)
               sum_(j>=1) min(A, lambda_j mu_j),

where each partition is padded by zeros. Thus the three-dimensional arbitrary carrier problem reduces exactly to two one-dimensional ordered integer profiles, with explicit geometrical realization. This is stronger than applying the continuous product bound |S|²<=ABC and rounding.

## Proof

Compress along a coordinate by replacing the points on each named parallel line by an initial segment of same cardinality. The projection omitting that coordinate is unchanged. In either projection retaining it, the union of line-coordinate sets at each shared other coordinate can only shrink: its compressed cardinality is the maximum of their lengths, no more than the original union. First relabel each coordinate to nonnegative ranks if necessary, then repeatedly compress in all three axes. Each nontrivial compression decreases the sum of coordinates, so the process terminates at a coordinate downset with unchanged size and no larger shadows. This argument preserves only the required budgets, not labeled geometry.

In a downset let lambda_j be the number of x positions at height z=j in its xz shadow and mu_j the analogous y count. Both decrease and have sums <=B and <=C. Each z-layer fits within a lambda_j × mu_j rectangle and contains at most A xy positions. This proves the upper formula (allow sum <= budgets; pad with additional parts one to reach equality without lowering the bound).

For attainment start with the two decreasing profiles. Let a_x=#j with lambda_j>=x and b_y=#j with mu_j>=y, using positive integer indices. Give every xy cell capacity h_xy=min(a_x,b_y). Select the A largest positive capacities or all if fewer, breaking ties in a coordinate-downward compatible order (e.g. lex in increasing indices). The result is a downset of xy positions, and put exactly h_xy cells above each selected position. Since the capacities decrease in each coordinate, the three-dimensional set is a downset. Its xz and yz shadows fit in the prescribed profiles, and its xy shadow has size <=A. Exactly lambda_j mu_j capacities are >=j, so the horizontal slice size is min(A,lambda_j mu_j), proving equality. In particular there is no additional hidden three-view consistency constraint after monotone compression for this extremum.

## Exact finite dynamic program

For fixed A let F(P,Q,u,v) be the maximum of the displayed sum with remaining profile sums at most P,Q, next entries at most u,v. It satisfies

    F(P,Q,u,v)=max(0,
      max_(1<=i<=min(P,u),1<=j<=min(Q,v))
          [ min(A,ij)+F(P-i,Q-j,i,j) ]).

Boundary is zero if either sum or entry bound is zero. Then V(A,B,C)=F(B,C,B,C). This is polynomial in the numerical budgets (at most O(B² C²) states and O(BC) transitions each), not a claim of polynomial cost in their binary encoding. Each optimal transition records a real attainable Ferrers layer and backtracking gives the entire 3D shape.

Two exact simple calibrations: V(1,B,C)=min(B,C); V(2,B,C)=max(min(2B,C),min(B,2C)), since the two xy cells of a downset must form a row or column. If A=B=C=k² the full k×k×k cube reaches k³ and the usual projection inequality proves optimality. Off that perfect square, the exact integer losses can be large.

Equal-budget maxima for M=1,...,16:
1,2,4,8,9,12,15,20,27,28,31,36,40,46,54,64.
At M=8 the floor of the continuum bound is 22 while the actual integer optimum is 20; at M=9 the cube suddenly reaches 27. These values come from paired profile enumeration. The complete closed expression for all equal M without the dynamic program remains a possible further simplification, not assumed.

## Checks

Enumerate all coordinate downsets in a 4×4×4 box as two-dimensional height arrays decreasing along rows and columns (232,848 arrays including empty). For each A,B,C in {1,2,3,4} record the maximal size and compare the partition formula. All 64 unequal budgets match. This replay covers all possible compressed shapes for those budgets, since the active length of each axis cannot exceed either face budget containing it. The analytic proof handles arbitrary budgets.

## Archive and peer crosswalk

* [Five-piece tournament cube and Zeckendorf–Ferrers pyramid](https://github.com/eliottcassidy2000/math/commit/28e4bd43508d3d4af01fad7938d0f8dcda1eedbb) distinguishes literal pieces from volume-identical decompositions; here the top-capacity construction explicitly produces a physical monotone voxel set rather than just matching projected areas.
* [Mixed-prime cycle tomography Ferrers cube trade](https://github.com/eliottcassidy2000/math/commit/c372f76c14311c27633ea6f34c29be38935824b5) uses different projections to eliminate cycle ambiguity. Here all three shadow constraints are jointly attainable at the optimized profile value, though the original carrier remains far from uniquely determined.
* [Binary pair-sum rank bucket plateaux and exceptional cube](https://github.com/eliottcassidy2000/abstract-structures/commit/5bdc6f1dd851a1dfc01e3707afd591f7fea245f1) illustrates abrupt discrete thresholds unlike smooth dimension heuristics. The integer projection values above identify such exact volume losses, with an actual construction behind them.
* Peer [all-alphabet insertion weighted slot moments](https://github.com/eliottcassidy2000/math/commit/3b56c85db2b0849d145b310f915b4838ef2588e0) shows identical degree profiles need not encode identical full marked lift counts. The monotone extremal volume problem is a complementary scoped case in which two ordered shadow profiles do suffice for the exact optimum, but not for reconstructing the original object. The peer's extension of 000161 to all-alphabet rank-two forest supports likewise illustrates why a faithful construction needs more than separate capacity estimates.

This is an exact finite three-face optimization for geometric carriers, not a machine simulation improvement, a memory hardness result or a number theoretic proof.
