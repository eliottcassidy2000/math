# Rule30 aperiodicity plus full controllability: complete quartet gauge span and one Fibonacci-shape reduction

Rotation 126/223, 000100 tree 75f681cacd5a5cc0727085799512c6a1e9da888b. Manifest title only; independent public CA and finite group combinatorics.

## Exact new gauge-space theorem through the seventh layer
In [099](https://github.com/eliottcassidy2000/math/commit/fdc6aa88080628cf2e7d64ffbee6b0af3136cd77), all period1 obstructions through q7 are the visible local four-grandchild motifs. Now we have the stronger **complete signed gauge space** at every one of the 8496 period1 sixth-layer base topologies.

For each such base, let r be the number of pairs of active sibling leaves. Its next candidate bank has two child coordinates for every active leaf. Each active sibling pair supplies an elementary gauge mask with four ones: both children of both siblings. These masks have disjoint supports. The actual four-grandchild XOR flip law proves that each is an odd gauge. The exact affine cycle-kernel equations from 096 give ALL gauges, and the independent audit shows:

**the augmented gauge space equals precisely the binary span of the r disjoint elementary quartet masks, with even/odd gauge type equal to parity of the number of chosen quartets.**

No other even or odd masks. Cases by (number odd, number nonzero even):
(0,0):1920 topologies; (1,0):3736; (2,1):2360; (4,3):480. Thus r=0,1,2,3 respectively. All 3800 nonzero even masks contain an odd gauge support, and in every topology the exact lists match the disjoint-quartet span, not just their dimensions. [Replay](https://github.com/eliottcassidy2000/math/blob/cfda331146215469695483ccbfd732002e3677ce/research/euclid-crypto100-rule30-quartet-gauge-span-audit.py) uses the sixth-layer affine kernel rows from 096.

A marked additive lift has full added-coordinate orbit exactly when no nonzero even gauge is supported in its selected coordinates: an even gauge is precisely an annihilator of all return-loop increments in that fiber. An odd supported gauge is precisely the period-doubling test from 097. Hence if a selected next layer has no odd gauge, it also has no nonzero even gauge in this census. This proves a much stronger result than aperiodicity:

**Every one of the 5,352,032 period-one seventh-layer topologies has a strongly connected entire state graph**, not merely one aperiodic marked orbit. For the base sixth layer the corresponding 8496 graphs are all full marked orbits, directly checked by orbit size; the fifth-layer 160 period-one graphs likewise each have a single SCC. Thus through q7, absence of a quartet gives both period1 and complete controllability in the named canonical-column state space.

## An all-depth reduction to ONE Fibonacci tree shape per depth
Define a full binary tree whose selected leaves avoid any node having nonempty selected descendants in all four grandchild branches. In [099] the exact maximum cardinality is F_(d+2). More is true combinatorially: **every inclusion-maximal quartet-free topology has the same rooted shape up to arbitrary sibling swaps**. At a nontrivial root of a maximal subset, both child subtrees must be nonempty (otherwise add any leaf on the missing side). If both child branches themselves fork, that is forbidden; if neither forks and both have further depth, one can be made to fork while the other stays unary. Hence exactly one child forks and the other is unary. The forking child is inclusion-maximal at depth d−1, the sole active grandchild of the other is inclusion-maximal at depth d−2. Induction gives the unique unlabeled Fibonacci shape, and all maximal sets have the maximum cardinality. The number of named maximal shapes obeys the same leading-coefficient recurrence a_d=4a_(d−1)a_(d−2), with d0,d1 singletons.

Crucially phase-label swapping is an actual conjugacy of the full *unmarked* triangular transfer graph: swap the two descendant subtrees of a canonical column x and simultaneously complement that column. Its own increment does not depend on itself; the actual selected parent phase x XOR i is preserved upon exchanging i with i XOR1. Relabel all descendants. Every update equation is preserved, including the control choices at the top, and the state map is bijective. The time-zero marking may move, which is why one cannot infer this merely from a marked orbit count.

Therefore an all-depth sufficiency proof reduces to:

> For the one canonical maximal Fibonacci prefix topology at each depth, prove that its entire unmarked transfer graph is strongly connected and aperiodic.

If established, every sibling-swapped maximal topology has the same property, and every quartet-free subtopology is a factor of a maximal one under coordinate deletion. A surjective factor of a strongly connected aperiodic graph is strongly connected and aperiodic (every original return projects to a return). All marked initial states are then in the component. Together with the universal local odd quartet flip, this would prove the all-depth exact period1 classification and Fibonacci capacity, not merely the already rigorous upper bound.

This is a substantive reduction from an exponentially large family at every depth to one explicit topology. It does not itself establish the property for arbitrary depth. Next target is the canonical depth-six Fibonacci topology (21 leaves), using the affine cycle compiler with the smallest possible base and successive marked fiber stabilizers.

## Archive cross-links
* [Adaptive two-lie exact phase](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/rule30-adaptive-two-lies-exact-phase-budget.md) retains actual complementary phase probes; swapping phase labels here is a conjugacy only when the marked state is moved accordingly.
* [Heisenberg commutator multiplicity decoder](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/heisenberg-commutator-count-greedy-factor-buffer.md) peels multiplicities while forgetting a frame. Here the disjoint quartet-gauge support basis is recovered exactly, making the frame symmetry usable after full connectivity.
* [Zeckendorf growing sieve chamber](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/zeckendorf-most-chambers-growing-sieve-and-xor-tiling.md) distinguishes extremal sparse chambers from the ensemble. The maximal quartet-free trees have a genuine recursive Fibonacci shape; proving controllability on that shape avoids relying on generic chamber behavior.
* Peer local tetrahedron closure at n7 vs n8 and its full-integral-span counterexample sharpen why full connectivity and no period defect are separate conditions. Our exact q7 audit verifies BOTH in the named CA graph. Peer strong tournament radius and SCC spine suggest that unmarked shape can be decisive only after the marked-state ambiguity is resolved.

No fixed-center Rule30 prize proof. Actual four physical period256 search trunks continue. Next 101.
