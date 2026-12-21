# Four rectangle equations certify both missing crown guards

The [single mod-13 rectangle obstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/4690dd41c3d89d6b52fef56f5bc3bed564768cf0/concepts/marked-path-jet-comparison/gilbreath-crown-unique-local-phase-obstruction.md) forces one uncovered site in the cap-six nine-corner chart with original wheel phase 271. The exact two-hole bound needs only **four** of the 36 possible prime/rectangle equations, entirely within the first two columns:

- Rows 2,3: impose the rectangle equation at 13, 19 and 23.
- Rows 1,2: impose it at 13.

All other rectangle identities can be discarded and the upper bound is still 43 of 45. It is sharp by the [fully additive 43-site construction](https://github.com/eliottcassidy2000/math/blob/4982af903a9fd85ff0730580378ead53e30dd660/research/euclid-gilbreath-cap-six-crown-additive-guard-ceiling.md). Among certificates **containing the original mod-13 equation**, four is minimum, and exactly 15 choices of the other three work.

## Small local witness

Write r_ij(p) for the phase of corner (i,j) at p. Suppose at most one hole is left. Even allowing arbitrary independent corner phases elsewhere, the original mod-13 obstruction forces this sole hole into rows 2,3 and columns 1,2. The two top corners in those columns are therefore covered fully. Their possible differences r₁₁(13)−r₁₂(13) form {0,6,12}. Enumerating the four lower corner lists, requiring the three lower rectangle equations, gives:

| Corner of sole hole | Number of lower phase tuples | r₂₁(13)−r₂₂(13) |
|---|---:|---|
| (2,1) | 2 | 11 |
| (2,2) | 4 | 11 |
| (3,1) | 0 | none |
| (3,2) | 0 | none |

Hence the fourth equation compares residues 11 and {0,6,12}, and equality is impossible. This links two different kinds of obstruction: the first rectangle forces a sacrifice, the two new primes route the location of the sacrifice, and the top rectangle rules out its resulting horizontal phase difference.

## Reproduction and minimality through the original equation

Take the corner sets T and hole sets H from the single-equation note. Independently at each corner, enumerate a quadruple of root residues at (13,17,19,23), excluding any residue hitting T. Put that quadruple in D₀ or D₁ if it covers all five holes or exactly four, respectively. Their sizes in row-major order are

    |D₀| = 2,3,4,1,2,3,1,13,26
    |D₁| = 74,100,124,61,87,111,43,218,234.

For the small witness table, enumerate D₀ products on the four lower cells, replacing one specified factor by D₁, and test those three equations. For anchored minimality, complete the array from the full corner lists (one D₁, eight D₀) and keep the arrays satisfying the original lower mod-13 equation. Here are exact replay tallies:

    hole corner        (2,1)    (2,2)    (3,1)    (3,2)
    arrays retained  198432   164736    14976    13104

For each of these 391,248 arrays, mark the set of other rectangle equations it satisfies. There are 10,095 distinct masks. Mark every 1-, 2- and 3-subset of each mask as feasible. Every singleton and pair of the other 35 equations is marked; exactly 15 triples are unmarked. Thus no single additional equation or pair can replace the three additions above. This minimum is relative to retaining the original equation; other unanchored certificates are not classified here.

The obstruction is for fixed small-prime compositeness guards in an arithmetic tensor, not for actual occurrence of prime blocks.
