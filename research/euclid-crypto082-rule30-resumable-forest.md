# Rule 30: exact resumable forest, 12 of 560,085 roots remain

Rotation 108/223, directory 000082 tree c27afdfcfd825d4835076ad6d9eca81c35d4e2d1. Manifest/title only suggested an abstract memory-budget question. All mathematics and code below concern ordinary public Rule 30, not any cryptographic construction.

## New results
Two finite revisits of the 35 previously pending short precursor roots have closed another 24 roots (10 in the [500,1000) band and 14 in [0,500)). This leaves **exactly 12 not yet exhausted**, including the single long precursor index 31464. The count of exhausted roots is 560073, of 560085. The prior physical lower bound 347495 post-defect columns remains valid; this is not a global upper bound.

| Band | Newly closed | Remaining | Replacement visits for selected roots |
|---|---:|---:|---:|
| [500,1000) | 10 | 6 | 8434347630 |
| [0,500) | 14 | 5 | 9394194566 |

Replacing their previous 35 * 100000000 capped visits, rather than adding replays, gives 47605327441 accounted visits across all roots, including the earlier 10-billion partial walk on root 31464. The IDs pending in the respective band-local lists are (1762,14981,16360,22674,24659,138943) and (48677,113850,118043,130147,173537). Further cap runs are underway, separately.

## Memory theorem and actual split

A right-boundary temporal column is a pair of 256-bit states a,b. A possible next column solves (1+R)c=a OR b. Precisely when a OR b has even weight there are two complementary solutions; otherwise there are none. The phase-normalized precursor and canonical doubling are as in [081](https://github.com/eliottcassidy2000/math/commit/966132dcacc0395270f7a519b66d54add47b101c).

A rooted binary continuation tree may be traversed with one frame (a,b,c,stage) for each level and a current path of branch bits. Stage 0 enters a node, stage 1 switches to the second child, stage 2 returns to the parent. Pause only immediately before counting a stage-0 node; save the stack, path, visits, leaves, maximum depth, tied count, and one best path. The continuation after restart is precisely the next unvisited node in depth-first order. Induction on the stack proves that repeated pauses preserve every count and the exact maximum: completed subtrees are never revisited, and an unentered node is never prematurely counted. No hash table or state-merging assumption is required. For temporal period P and depth D the active memory is O(PD) bits, plus O(D) path and counters; arithmetic bounds of the counters are separate. Splitting at a fixed depth gives independently resumable, disjoint subtrees. It is not a constant-memory exhaustive search.

For root 31464 (length1149), split the period256 continuation at depth2048 after its promoted column. The exact truncated tree contains 3333625 visited prefix nodes, 1665226 terminal leaves, and 3174 unvisited frontier roots. Check: 3333625 = 2*1665226 + 3174 - 1. This identity follows by counting edges in the finite full binary tree and generalizes to every checkpoint: N visited nodes and L known leaves imply N-2L+1 unvisited boundary roots. Those boundary roots are represented implicitly by the DFS stack, not all stored separately.

Three successive runs with budgets 100000,1000000,100000000 new visits **per pending task** gave:

| per-task new budget | closed frontier tasks | open | cumulative nodes including prefix | known leaves | maximum witnessed post-defect horizon |
|---:|---:|---:|---:|---:|---:|
| 100000 | 3163 | 11 | 5304052 | 2649057 | 4994 |
| 1000000 | 3167 | 7 | 13626742 | 6808686 | 7305 |
| 100000000 | 3172 | 2 | 227392823 | 113684080 | 41117 |

The outstanding two frontier IDs are 66 and 436. The third-run visited forest therefore has 24664 implicit unentered boundary roots. This new scan overlaps the earlier ten-billion-node walk; its visits are **not added** to that larger known lower accounting. It is a reusable exact proof structure, not a better physical lower bound. A fourth pass continues the two unfinished tasks.

Exact C++ replay: [checkpoint implementation](https://github.com/eliottcassidy2000/math/blob/78af24fbdb847a7a19367b4f26947c07790c616c/research/euclid-crypto082-rule30-checkpoint.cpp). Compile g++ -O3 -fopenmp -march=native. Invoke the binary repeatedly with arguments 2048 and the successive budgets above on the same local checkpoint directory. Checkpoints are local machine binary files. The implementation's output records full task counts and a witness; it does not claim that interrupted file writes are crash-proof.

## Structural dictionary
* [Dyadic time phases and spatial circular folding](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/rule30-stationary-dyadic-phase-fold.md): aggregate reflection sums discard the named time order, whereas the exact checkpoint keeps that order via the full temporal column.
* [Two characteristic guards](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/rule30-characteristic-wedge-two-guard-test.md): the actual moving light-cone comparison is not the same as an eventual temporal-period return. Preserve the starting marker; neither a compressed tree nor a periodic boundary proves the stationary Rule30 prize.
* [Antiperiodic entrance forest](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/rule30-antiperiodic-entrance-forest.md): the split here implements the exact named-root/descendant forest, without folding cousins into a common state.
* Peer connection: the channel's Gilbreath cap-20/22 successor-language finite closure applies the same distinction between a genuine terminating search and a periodic quotient with hidden continuations. The cap counts here are independent exact finite-tree facts, not a Gilbreath or fixed-center Rule30 proof.

Next 083; continue the exact remaining roots.
