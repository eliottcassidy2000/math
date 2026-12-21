# Six routed schedules and two different 62-move constructions

Extend the [rooted-tree width-transfer construction](https://github.com/eliottcassidy2000/math/blob/7f70af3fbb5d1bfddbe1d57d7e0593b9c139bfb0/research/mondrian-24-cell-rooted-tree-width-transfer-62.md). Keeping its box placement and the same three-piece rectangle primitive, consider any rooted tree of transfers among the four coordinates, with the short fourth coordinate as root. Each nonroot donor sends its full accumulated surplus only after receiving all descendant transfers. A subtree containing k long coordinates sends a factor t^k, since each long width needs to shrink by t. Up to permutations of the three long coordinates, there are six linearized schedules, including three schedules for a path of length two plus a separate leaf at the root. All eight choices of reflecting each receiving coordinate have been checked by exact quartic-field feasibility.

| Ordered stages (donor, receiver, exponent) | Feasible net labels by reflection mask 0,…,7 (first stage low bit) |
|---|---|
| `[[0,3,1],[1,3,1],[2,3,1]]` | 90, 94, 96, 92, 96, 93, 94, 82 |
| `[[0,2,1],[1,2,1],[2,3,3]]` | 72, 70, 70, 65, 66, 66, 66, 62 |
| `[[0,1,1],[1,3,2],[2,3,1]]` | 79, 77, 81, 76, 86, 81, 77, 75 |
| `[[0,1,1],[2,3,1],[1,3,2]]` | 88, 84, 90, 85, 89, 82, 83, 79 |
| `[[2,3,1],[0,1,1],[1,3,2]]` | 88, 90, 84, 85, 89, 83, 82, 79 |
| `[[0,1,1],[1,2,2],[2,3,3]]` | 73, 69, 62, 63, 72, 68, 65, 66 |

The rooted fork achieves 62 with all three reflected, as reported previously. A different geometry ties it: the rooted chain 0→1→2→3 with factors t,t²,t³ achieves **62 with only the middle receiver reflected**. It uses 100 orthant-stage cells instead of the fork's 102. The exhaustion is for these 48 ordered receiver-reflection schedules, not arbitrary dual forests, placements, or mixed changes of cutting rule.

## Replay modifications

Use the [62-move field arithmetic and exact 4-variable elimination](https://github.com/eliottcassidy2000/math/blob/7f70af3fbb5d1bfddbe1d57d7e0593b9c139bfb0/research/mondrian-24-cell-rooted-tree-width-transfer-62.md). For each ordered stages array in the table run the orthant and label loop eight times indexed by bits. Replace its unconditional receiver reflection by

```js
const reflected=(bits>>k)&1;
const y=reflected?{a:neg(X[j].a),b:sub(O,X[j].b)}:X[j];
const dy=reflected?sub(beta,[Z,O,beta][q]):[Z,O,beta][q];
```

The rest of the exact feasibility and unique label count is unchanged. A label is a fixed physical shift, so the count gives a valid upper bound even without checking coincidences. For the chain, injectivity also follows from the first two coordinates in order: coordinate 0 reads its wrap and stage-0 label via the t coefficient; coordinate 1 (subtracting the now known stage-0 incoming move) reads its wrap and the stage-1 label via the irrational t² coefficient. Coordinate 2 similarly reads stage 2 after subtracting the known incoming move, using t³. The wrap last coordinate is determined by the other wrap entries. Thus the chain's 62 labels are genuinely 62 distinct physical displacements.

The tie shows that minimizing the routing depth is not the same as minimizing translations. The path can pay the same move cost as the fork, but needs a different orientation pattern because it redistributes the intermediate rectangle regions differently.
