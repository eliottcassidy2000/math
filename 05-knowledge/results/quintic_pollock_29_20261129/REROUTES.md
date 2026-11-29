# When can all five arc switches be made one detour at a time?

**FINITE-EXACT.** At 29, all 80 edges of the five-dimensional orientation cube can individually be lifted to a single detour of a simple square-sum circuit. At **32**, one can first keep changing the current circuit in response to *any next* requested bit, for as long as desired. At **33**, one can first choose just *one circuit per mask*, in advance, and still make every bit change by one detour.

A detour replaces a proper nonempty path in the current simple circuit by another path with the same endpoints whose interior misses the current circuit. Require the two circuits to share the complementary nonempty path. Their union consists of three internally disjoint paths with common endpoints (a theta graph). Signatures here always retain the five roots 2 through 6; at order 33 root 8 has appeared and is discarded along with root 7. The five positions can be cyclically reordered as in [the field reading](FIELD.md) without changing any of the thresholds.

| Square-sum order | Simple circuits | Cube edges reachable individually | Circuits from which all future bit requests can be honored | One fixed circuit per mask works |
|---:|---:|---:|---:|---|
| 29 | 1,788 | 80 | 0 | No |
| 30 | 2,645 | 80 | 0 | No |
| 31 | 3,965 | 80 | 0 | No |
| 32 | 6,650 | 80 | 246 | No |
| 33 | 20,304 | 80 | At least 32 | Yes |

No smaller order can give any of the three coverage properties, because before 29 even the masks fail to span five bits. All three properties persist above their respective thresholds for the retained five bits, since the same circuits and path replacements remain available. At 32 the unique spanning necklace has signature zero. It permits only **two** one-bit detours, both changing the root-3 bit, and is outside the set of 246. The ability to answer future requests already distinguishes circuits with identical current masks.

To certify the table, represent a simple circuit by the subset of the graph's edges that it uses. Each such subset is enumerated once by starting at its least vertex and choosing one of the two orientations. For candidates \(A,B\) of neighboring masks, \(D=A\mathbin\triangle B\) must be a simple circuit. The common portion of \(A,D\), including isolated common vertices, is a union of paths and isolated vertices. Consequently the condition of a single nonempty shared path is exactly
\[
 E(A)\cap E(D)\ne\varnothing,\qquad
 |V(A)\cap V(D)|=1+|E(A)\cap E(D)|.
\]
Testing these conditions gives every admissible detour, without selecting a preferred witness for any mask.

Next repeatedly discard each circuit with no surviving neighbor for some bit. A discarded circuit admits a finite adversarial sequence which exhausts the responses (the requests may depend on the current circuit). Every surviving circuit admits an indefinite causal response because there is a surviving neighbor for each bit. This largest closed family gives the number of circuits from which an indefinite response is possible. For a fixed choice, restrict one mask at a time to a single circuit, prune again, and branch on the smallest domain. Exhausting those domains at 32 gives impossibility. At 33 the [32 circuits of an explicit section](circuit_section33.txt) suffice for the positive result. Row number starting at zero specifies the mask. Bit positions in a row enumerate the graph edges in lexicographic order of the smaller and then larger endpoint, beginning with bit zero. [Enumeration, search and certificate check](reroutes.py)

The new edge at 33 is 31–33 of sum 64. Any fixed choice of representatives for all 80 switches must use this edge in some representatives and omit it in others. Forbidding it leaves 376 circuits that can answer arbitrary future requests, yet the fixed-choice search still fails. Requiring every current circuit to use any single prescribed physical edge leaves an empty responsive family, for each of the 49 choices of edge. Thus the freedom to move the physical support is already necessary at the first fixed-choice order.

For any fixed five-vertex tournament, read the five bits as contacts of a sixth vertex. The fixed choice at 33 realizes *every sequence* of flips incident to that sixth vertex by simple circuit detours, returning to exactly the same representative whenever its contact mask returns. At 32 the current circuit may retain additional information about the route. The [minimum seed covers](SEEDS.md) specify which five-vertex tournaments are needed to achieve prescribed path counts and class links by this operation.
