# A balanced nine-coordinate quinary cover must be a one-factorization

In the [nine-vs-ten quinary bracket](https://github.com/eliottcassidy2000/math/blob/8970aa72cd1711f985f1972d7b64c72519b9eb4f/research/rainbow-menu-matching-cut-lower-bound-and-quinary-bracket.md), suppose all nine coordinates are balanced, with one singleton and four pairs. Adding the marked auxiliary vertex gives nine perfect matchings on ten vertices. **No edge may repeat.** Consequently the matchings must be a one-factorization of K₁₀. The remaining balanced question is exactly whether a one-factorization has a completely crossing factor for every 5–5 cut. This rules out arbitrary nine-matching candidates before testing any cuts, but does not rule out nine coordinates with unbalanced coordinates.

## Three-vertex restriction

Fix three vertices a,b,c, including the auxiliary vertex if desired. There are exactly 21 balanced cuts (with unlabeled shores) putting those three together: complete their shore by choosing two of the remaining seven. A perfect matching with an edge internal to the triple cannot cross any of those cuts. A matching with no internal edge can cross exactly four: the triple's three partners must be opposite, and each of the two remaining matching edges gives a binary choice. Thus at least ceiling(21/4)=6 of the nine matchings avoid the triple. At most three matchings contain an internal edge, and no matching contains two edges of that triple. If m_uv is edge multiplicity, then
```
m_ab + m_bc + m_ca ≤ 3
```
for every triple. Were m_ab≥2, summing this bound over the eight other vertices c gives
```
8m_ab + 2(9−m_ab) ≤ 24,
```
hence m_ab≤1, a contradiction. The 45 distinct chosen edges fill K₁₀.

There is an exact rooted interpretation: in a balanced nine-cover each of the nine old positions is the singleton in exactly one coordinate (its pair with the auxiliary vertex). This cannot be arranged merely by permuting symbols after the fact; repeated singletons are an immediate certificate of failure. Conversely a one-factorization's transversal coverage is exactly the original rainbow requirement after deleting the auxiliary vertex and keeping its partners marked.

## Restricting the nonbalanced branch

Any nonbalanced surjective 9-position, five-class coordinate has capacity at most 12, not merely 15: the possible profiles up to permutation are (5,1,1,1,1), (4,2,1,1,1), (3,3,1,1,1), and (3,2,2,1,1). With b balanced coordinates, pairwise overlap of balanced matchings gives union ≤16b−(b−1). For b≥1 the complete nine-coordinate family therefore covers at most 109+3b cuts. Thus b≥6. If b=6, all three nonbalanced coordinates must have capacity 12, since capacity 9 or lower in any of them drops the upper bound from 127 to at most 124. If b=7, the two nonbalanced capacities sum to at least 20. If b=8, the balanced union is at most 121, so the last coordinate must cover at least 5 cuts. Neither bound decides the corresponding cases.

The proof uses the auxiliary mark to pass from color classes to one factorization, and triple cuts to expose a repeated edge that a total capacity comparison misses. No connection to actual prime-run existence is claimed.
