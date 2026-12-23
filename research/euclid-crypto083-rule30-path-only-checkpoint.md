# Rule30 path-only checkpoints: exact information/work tradeoff

Rotation 109/223, 000083 tree d83ec2d6156c65e7c0d85e65862a11b022bf2cbb. Manifest title only; independent combinatorics about optimal encodings of a public cellular-automaton traversal.

## Compact checkpoint theorem
Fix a known root pair and deterministic left/right child maps of the binary continuation tree, as in [082](https://github.com/eliottcassidy2000/math/commit/ff55bbdbb253b0d9586ea82f474f76d899b8171f). A paused pre-order DFS (pause before entering the next unvisited node) is completely specified by the next node's named branch word w, along with the visit/leaf counters and best-path record. No spatial state need be saved. Recompute the root-to-w path, storing its ancestor frames when resuming. At each ancestor the stage is 1 if the next branch bit is 0, and 2 if it is 1. The next unentered frame has stage 0. All generated pairs and their appropriate complementary options are forced by the word; no ambiguity. Reconstruction uses exactly |w| child computations, not the potentially billions of nodes already visited. The saved record uses |w|+|bestword| bits plus length/count fields. The active reconstructed stack is still linear in depth times period; this is a **persistent checkpoint** compression.

For the underlying arbitrary full binary tree of maximal depth D, there are 2^(D+1)-1 possible next nodes and a completed state. A fixed-width exact locator requires at least D+1 bits, and one suffices in D+1 bits: encode w as a binary integer with a leading 1 followed by w, reserving 0 for completion. This is universal worst-case optimal for such trees, not a lower bound for the particular Rule30 tree. If the entire tree and expensive rank-unrank procedures are available, the preorder rank costs ceil(log2(N+1)) bits for N nodes plus completion; the tradeoff is that rank decoding generally traverses closed subtrees.

## Independent actual replay
At the end of the third checkpoint pass, the last two frontier tasks of long precursor 31464 both had 101100000 visited nodes. The following test reconstructed **every ancestor pair, next canonical column, and stage** independently from each saved active branch word and its task root, comparing to the original stack:

| task | next depth | best depth | stack data bytes | packed path+best+counts bytes | known leaves |
|---:|---:|---:|---:|---:|---:|
| 66 | 22450 | 34833 | 2514512 | 7194 | 50544356 |
| 436 | 26627 | 37919 | 2982336 | 8101 | 50543313 |

Both match bytewise mathematical fields; the packed sizes use 32 bytes for counts, lengths and tie/depth fields, plus two rounded packed strings. Thus checkpoint storage drops by factors greater than 349 and 368 respectively (stack alone compared against complete compact payload). The root identifier and split prefix are common known context.

A further independent check proves the exact live frontier law: when next unfinished word w is known, the unvisited part partitions into its own subtree and one right-sibling subtree for each zero bit in w. Hence N-2L+1=1+#zeros(w), where N,L are the prior visits/leaves. The two frontier counts are 11289 and 13375. The compact audit explicitly verifies the identity for task436 in a second pass. Task66 closed during that pass, with **2786525909 nodes, 1393262955 leaves, maximum local depth134876, four tied deepest descendants**; its overall horizon is 138074. It satisfies N=2L−1. Exactly one split task of the long root remains. This result is independent of the earlier partial 347495-column lower bound, which still stands. The other short-root cap runs are still ongoing (two further small-band roots known closed).

Source: [compact locator audit](https://github.com/eliottcassidy2000/math/blob/d6c14920a13463aaaaa3313a49ea17c1e93870af/research/euclid-crypto083-rule30-compact-checkpoint-audit.cpp), run on the 082 checkpoint state after pass3 (if rerun after pass4, a completed task will be skipped).

## Archive cross-links
* [Birth-phase pruning and tail-width envelope](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/rule30-birth-phase-pruning-and-exact-tail-width-envelope.md) separates the worst birth and final synchronization: our remaining branch positions likewise cannot be replaced by a mere maximum-depth scalar.
* [Moving-rim attractor phase and ancestor collars](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/rule30-moving-rim-attractor-phase-and-ancestor-collars.md) separates inverse states and physical marks. The compact path retains the marked ancestor information, not merely the final phase.
* [Right-pivot consecutive phase decoder](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/rule30-right-pivot-pair-differences-consecutive-phase-decoder.md) has 51 exact arc reads for time mod131072. The locator bound is a different resource: a persistent address, not physical observations.
* Peer's marked affine slide-turn mixture distinguishes the final recorded slope from its unmarked marginal. Similarly, retaining the exact next branch rather than only its depth retains the omitted conditional history. This is a structural analogy, not an identity in distribution.

No fixed-center Rule30 prize proof. Next 084.
