# One composite predecessor rules out the expensive prime assignment

The [eleven-witness optimum](https://github.com/eliottcassidy2000/math/blob/2715d131ebb6e1fe75bc27816d2327284e050a55/research/gilbreath-peak-unindexed-eleven-global-minimum.md) counts only positive primality observations. A single **negative** fact rejects the same rank assignment, although the disputed value itself is prime.

In the two-anchor 2909-wheel fixture, rank 968183 is forced to 14957519, and rank 968184 must be drawn from
```
14957561  14957573  14957581  14957633
```
The only predecessor of 14957573 at rank 968185 is therefore 14957561. But

    14957561 = 3307 × 4523.

Exclude that candidate everywhere and the disputed assignment is impossible, without supplying any extra rank or prime-ending bit. The one negative witness is optimal for excluding the assignment since it was feasible with zero extra facts. The explanation is a forced predecessor edge in the layered graph, not compositeness of the false-but-prime assigned value.

In the standard raw window [967754,968226], exact bidirectional NFA replay after excluding that single value gives width **530** attained at row 23 and agreement at row **101**, versus width 2359 and agreement 139 without the exclusion. Reproduce by rejecting C[y]===14957561 in the candidate-edge loop of [the standard replay](https://github.com/eliottcassidy2000/math/blob/3b3f2f5fc40b201880cd3b6eaffc4b6265edbebc/research/hadamard-gilbreath-peak-width-one-indexed-anchor.js) before running mode 2. This is not the width-61 eleven-witness certificate; removing one rank assignment does not fix the whole remaining arithmetic language.

For the positive-only budget, enumerating all hitting sets of size eleven against the 146 masks of the preceding note yields exactly **24** optimal banks. Their common intersection is precisely the five forced singleton witnesses. Thus the two observation models have sharp exclusion costs 11 versus 1, not comparable costs for a mandated peak width.
