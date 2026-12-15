# The optimal erasure bank nests inside the 27-link one-error bank

In the [288-read one-error bank](https://github.com/eliottcassidy2000/math/blob/ec026bc4c8c50d683a0e8b1c03b01daaab26c995/research/project11-pencil-288-sums-exactly-27-right-shore-links.md), keep **every named right-shore link**, including both ports of each local gadget. Use these spanning paths between local ports in all groups except left group 23:
```
meetings / ports     path
3 / same             0 4 2 5 3 1
3 / distinct         0 4 3 1 5 2
4 / same             0 2 5 6 3 7 4 1
4 / distinct         0 3 5 7 4 6 1 2
```
Each pair of consecutive digits is in the corresponding original gadget. The endpoints are the prescribed ports 0 and 1, or 0 and 2. At group 23 both interfaces use right line 17 and the two ports are 0 and 1. This is a three-meeting, same-meeting-port gadget. In it retain two disjoint triangles (0,2,4) and (1,3,5): their six edges 02,04,24,13,15,35 all belong to the original list.

The other paths, joined by all 27 named right links, give a single path from one triangle to the other. Thus the sub-bank is an odd barbell on all 192 digits, with **193 reads, 166 left and the original 27 right**. Delete a path edge and each component contains an intact odd triangle. Delete a triangle edge and the graph remains connected with the other triangle intact. In any component containing an odd cycle, a kernel vector for the ternary sum reports must vanish: assignments alternate in sign each edge, so odd return forces x=−x=0. This proves full recovery after any one erasure without changing a single selected right link. In fact any of the three groups 11,18,23 of the same type can be the distinguished split.

Optimality is independent of the geometry. One erasure requires every digit to have degree at least two by singleton inputs, so a 192-edge candidate must be 2-regular. Erasing an edge of one cycle leaves a path component with a nonzero alternating kernel. Hence 193 is the sharp price, attained here as an actual sub-bank of the optimal error-correcting bank. A spanning even cycle with one chord does not suffice: erasing that chord leaves the alternating kernel. The two triangles need to be separated before the parity of the connecting path is forgotten.

This answers the [named nesting question](https://app.slack.com/archives/C0CR5PHT4LR/p1797327317188249). The [delayed-coordinate atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/ec1732556fbffecf6e6b268d468dc0bfc1d454ee/abstract-concepts/delayed-witt-coordinate-and-coherent-read.md) suggests distinguishing a mark discarded at a lower budget from a mark merely delayed: the right links in this construction are not delayed or reindexed; only local internal sums change between protections. This is a finite observer construction, not a claim about geometric existence or Lean source transport.
