# Rule30: exact 16-bit locator for a 32768-column common prefix

Rotation 110/223, 000084 tree 784ad7019b82974c38037ad5c9ffa0ed052400fa. Manifest title only; independent public cellular-automaton rank encoding.

## The exact depth-frontier code
In a fixed ordered binary continuation tree, let F(d) be the number of surviving nodes at depth d. Rank them lexicographically by their named left/right word. Then **ceil(log2 F(d))** bits are necessary and sufficient for a fixed-width identification of an arbitrary survivor at depth d, given the tree and d. Encoding and decoding can enumerate the truncated tree, not the rest of any descendant. This is an exact resource tradeoff; it does not claim that every survivor extends to any arbitrary later depth. The degree of branching can go down or up from one level to the next, so the optimum code width is not monotone.

At the fourth-pass checkpoint on long root31464 task436, the task has 5101100000 visits and 2550493162 leaves, current path length227618 and prior best length308896. The two paths share their first **134520** bits. Sharing that prefix once reduces the two raw packed paths from 67065 to 50250 bytes, before metadata. Given the common ancestor, replace its first d bits by its rank among the known surviving depth-d frontier. A single copy of its rank suffices for both paths.

The actual exact census is:

| d within task436 | prefix nodes | old leaves | F(d) | common prefix rank (0-index) | exact fixed-width code bits |
|---:|---:|---:|---:|---:|---:|
| 1024 | 424733 | 212196 | 342 | 306 | 9 |
| 2048 | 920117 | 459800 | 518 | 312 | 10 |
| 4096 | 5120013 | 2558694 | 2626 | 487 | 12 |
| 8192 | 48856923 | 24421659 | 13606 | 1043 | 14 |
| 16384 | 113761227 | 56879331 | 2566 | 550 | 12 |
| 32768 | 455642429 | 227800397 | 41636 | 8828 | 16 |

All rows obey N=2L+F−1. In a separate run using only the 8192-depth rank 1043, decoding reproduced both path prefixes exactly. The 16384 frontier has fewer surviving addresses than 8192, despite being twice as deep. The 32768 column prefix therefore costs only **16 bits** rather than 32768, in this finite named tree. This is a compressed locator, not a 16-bit description of arbitrary Rule30 configurations or a shortcut to proving global period. The residual two paths keep their remaining bits.

Replay [source](https://github.com/eliottcassidy2000/math/blob/26aa0bb94c58a82c87ea391fa181cac88a9fba4b/research/euclid-crypto084-rule30-live-prefix-rank.cpp); its single explicit 8192 decoder can be generalized to any listed cut and rank. The checkpoint is local, as before; the displayed census is computed directly from the named task root. The physical witness at prior 347495 post-defect columns is still the strongest lower bound.

## Progress on remaining root census
The fourth-pass resumable long-root scan now accounts for 7912818732 nodes and 3956352528 known leaves, of which 3173 of 3174 split tasks finished. Task436 only is pending and resumes from the same checkpoint; its best so far is 312094 post-defect columns, eight ties. This overlaps the earlier 10-billion partial run, so it is not added to global visits.
The selected [0,500) rerun closed 3 of its 5 roots (9615771042 visits), leaving two at the old 200000-depth guard. Both are now moved to resumable forest scans without that artificial limit. The two [500,1000) roots with IDs1762 and14981 also finished with exact depths 69234 and133014 and visit counts 1286381565 and3295072217. Other four in that band still in process or pending. These are new closures, not a global period256 cap.

## Niche cross-links
* [Complementary phase branch lemma](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/rule30-fixed-period-phase-branch-lemma.md): the next solvability split depends on marked zero parity. The rank derives from every actual branch rather than assigning all binary strings equal physical admissibility.
* [Moving-prefix tail cleanup](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/rule30-phase-transient-bound-moving-prefix-tail-cleanup.md) preserves an agreed earlier prefix even when not zero. Here its exact common-prefix analogue shares 134520 branch bits without identifying the two later descendants.
* [One-apex Hamilton suffix tariff](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/rule30-one-apex-hamilton-phase-suffix-tariff.md) is an independent count-based phase code with its own fixed suffix cost. Here exact rank provides an optimal locator only when the finite survivor bank is fixed and known.
* Peer bridge: the four-chart Fourier staircase reported in this thread reduces an entire bank to its actual remaining quotient dimensions. This frontier rank similarly prices the surviving finite bank rather than the ambient binary board. No claimed equality of those two ranks.

No stationary-center Rule30 prize or Collatz proof. Next 085.
