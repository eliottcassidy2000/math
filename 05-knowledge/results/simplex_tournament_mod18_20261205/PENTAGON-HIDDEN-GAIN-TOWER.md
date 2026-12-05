# A hidden pentagon gain can grow while all seven deletion profiles agree

This is a follow-up to the [five-vertex collision](CHESS39-TETRAHEDRAL-TRANSITION.md). Start on the ordered vertices 0,…,4, reverse 04 and 13, and compare the two orientations of 01. Mark S={0,1,2}. Add a homogeneous transitive module of k new vertices, each beating 2 and losing to the other four core vertices. The order inside the module is transitive and fixed.

For a permutation of the retained core, select the gaps in which the module appears; an unselected internal gap requires the forward core arc, and a selected gap requires its preceding core vertex to beat the module and the module to beat its following core vertex (with the missing condition at the ends omitted). A path can visit the module at most twice, since leaving it to a core vertex requires vertex 2. With a nonempty module there is one legal filling for each one-gap pattern, and 2^k−2 legal fillings for each two-gap pattern. The vertices assigned to a gap must appear in the unique transitive order. For k=0 only the zero-gap patterns are relevant. This gives the following exact table by summing over core permutations and gap choices (mask bits are marks 0,1,2):

| Mask deleted | 01 forward, a0/a1/a2 | 01 reversed, a0/a1/a2 |
| ---: | --- | --- |
| 0 | 15 / 31 / 14 | 13 / 29 / 13 |
| 1 | 3 / 9 / 5 | same |
| 2 | 5 / 13 / 6 | same |
| 3 | 1 / 5 / 3 | same |
| 4 | 5 / 5 / 0 | same |
| 5 | 1 / 1 / 0 | same |
| 6 | 3 / 3 / 0 | same |
| 7 | 1 / 1 / 0 | same |

Thus every one of the seven entire deletion profiles agrees for all k, and the marked triangle remains transitive. For positive k the totals are 14·2^k+3 and 13·2^k+3, differing by **2^k**. At k=1 this extends the hidden unit shift (29↔31); later it magnifies it. The data omitted by the deletion-and-triangle observer can grow without bound in a single guarded one-arc switch. This does not give an arbitrarily prescribed height or a family with constant +2.

For another finite check, allow any common comparison row of the module against all five core vertices. The full-growth profile means the vector counting possible gap sets at each size, so equality is an all-k condition. Among the 32 rows, exactly four preserve equality of all seven deletion profiles: module beats none, only 2, everyone except 2, or everyone. Only the two trivial homogeneous terminal/prefix rows keep a constant +2 for all k. Both nontrivial rows give the same growing difference above. The test is independent of the number of new vertices.

Replay pseudocode:
```
for row in 0..31:
  for mask in 0..7:
    for p in permutations(core vertices not in mask):
      for G in subsets of gap positions 0..len(p):
        discard if a selected gap has an illegal module contact
        discard if an unselected internal gap has no core arc
        a[flip][row][mask][len(G)] += 1
```
