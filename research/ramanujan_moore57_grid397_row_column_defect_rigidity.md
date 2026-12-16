# A 397-coclique has only two possible row/column profiles

Continue the [399-extension theorem and edge-grid 397 screen](https://github.com/eliottcassidy2000/abstract-structures/blob/9162f22e64e23bb130a66568c7f8a3c1c309b3c3/abstract-concepts/moore57-399-coclique-extension-and-edge-grid-397.md). Conditional on a degree-57 Moore graph and an independent 397-set S in the edge-rooted 56×56 grid, the distributions of S along the two marks have just these possibilities, up to exchange of the marks:

1. On each axis, five lines contain eight sites, and the other 51 contain seven.
2. On one axis, six lines contain eight sites, one contains six, and the other 49 contain seven. On the other axis use the first profile.

In particular a 397-set could not concentrate nine sites on even one row or column. It must also have at least 25 negative contact-defect units in the exterior grid. These are necessary conditions only; neither profile is known to be realizable.

## Read the defect on both marked axes

For v outside S put x_v=8−|N(v)∩S|. By the Moore identity, on the complement of S with induced adjacency B the defect satisfies
```
  Σ x_v(x_v−1)=174,     Bx=3·1+7x.
```
Both pivot endpoints have x=8, so the residual budget after excluding them is 62. By the earlier theorem there is no third blind vertex (not needed for the arithmetic bound below).

For a row head with r members of S in its row, x_R=8−r. Its other non-grid neighbor is one pivot of weight 8. Therefore the sum of x over its row of available grid sites, excluding S, is exactly 7(8−r)−5. For r≥8 this is negative: at least 7(r−7)−2 units of negative defect mass must occur in that row. The same holds across columns. Here a negative entry x=−d contributes mass d, and consumes d(d+1) budget units.

For one axis call a line heavy if r≥8. Let L be the number of heavy lines and P=Σ(r−7)_+ the total overload. Because |S|=397=56·7+5, P≥5 and the total underload is P−5. The grid negative mass demanded by the heavy lines is at least D=7P−2L≥5P. With residual budget 62 the total negative mass M in the grid is at most 31, so P∈{5,6}.

## The cost of fitting the same negative mass in two frames

Use (L_a,D_a) for the two axes. Set E to the budget consumed by the *heads* of all rows and columns, before counting any grid sites; E is nonnegative. The mass in the intersection of the two heavy strips is at least D₁+D₂−M. On the other hand at most L₁L₂ distinct grid sites lie there. Beyond one unit at each negative site, each additional unit costs at least two in the extra budget above 2M: d(d−1)≥2(d−1). It follows that the intersection mass is at most L₁L₂+(62−E−2M)/2. Cancel M to get the joint veto
```
   D₁ + D₂ ≤ L₁ L₂ +31−E/2.
```
This is a named overlap constraint rather than two independent marginal capacities.

If P=6 then 42−2L≤31 forces L=6. The one underloaded line has occupancy six, consuming two head units. If both axes are of this type, E≥4 but 2M≥60, impossible. If P=5 there is no underload and L≤5. When either P=5 axis has L≤4, its D≥27; using the other axis's maximum L≤6 gives a contradiction if the other is also P=5 (D≥25, L≤5, so 52>20+31). If the other is P=6, its D=30 and E≥2, so 57>24+30. Thus any P=5 axis has L=5 and all overloads equal one. This proves the two profiles.

In case 2 the budget is saturated: the underloaded head pays two, there are exactly 30 negative grid sites all of value −1, all in the six heavy lines of that axis with five in each line. At least 25 of those sites lie in the intersection with the other heavy strip. In case 1 each axis demands at least 25 negative units in its five heavy lines, so at least 19 units lie in the marked 5×5 overlap. These concentrated negative sites are a smaller target for the girth-five square-neighborhood test. A negative site of magnitude d must have neighboring negative mass at least 7d−3, plus all its neighboring positive defect; the wings are now nonnegative. The overlap argument alone does not eliminate either case.

## The 26-site core can only replace one corner by an edge

Combine the independent [unit-weight core and exclusion of 25 sites](https://github.com/eliottcassidy2000/math/blob/0ffed0813e78e79a2b07fd73bc0762704a98859a/research/moore57-397-coclique-rigid-negative-contact-core.md) with the two-axis profiles. If the negative core has exactly 26 cells, each bank has five heavy lines (profile 2 already needs 30 cells). There is at most one core cell outside the five heavy rows and at most one outside the five heavy columns. A core cell outside both would have two positive wing heads, hence needs at least six negative neighbors by Bx=−4. But there are at most six occupied rows, giving at most five possible neighbors, one per other row. So those two exceptions cannot coincide. Nor can there be an exception on just one axis: that cell needs at least five negative neighbors, but all negative cells would then occupy only five lines on the opposite axis, allowing at most four neighbors there. Since 26 do not fit inside 5×5, there are exactly two exceptions, one on each axis.

The other 24 cells fill the heavy rectangle except a single corner. The missing corner must be at the heavy row used by the outside-column cell and the heavy column used by the outside-row cell, because each heavy line needs at least five negative entries. Both exceptional cells have negative-core degree exactly five and **must be adjacent**: each needs a negative neighbor in the sole extra line on the other axis. All their other neighbors outside S, except the one positive wing head apiece, have x=0, since the five negative neighbors use their whole defect budget. This leaves a single shape with a forced edge to test, but it is not yet a contradiction.
