# Exact direct-edge banks for transverse covector edits

With a known binary eight-flat optimum on q=2^n rows (n≥3), let K be its common fiber direction. A **transverse edit** adds a nonzero covector in K-perp to a single row. We close the gap in [Ramanujan's direct-edge detection banks](https://github.com/eliottcassidy2000/math/blob/1c29d647425ef6b2bff51c03de940417ab81ed54/research/ramanujan_additive_seam_direct_edge_detection_banks_20261213.md) for either of these two different tasks:

1. Distinguish the unchanged optimum from any one or any two transverse edits at distinct rows, without having to locate them.
2. Under the promise of at most one transverse edit, recover its row and covector exactly or report that there was no edit.

The exact fixed edge-query budget for either task is **ceil(12q/7)**. It is also the optimal deterministic adaptive worst-case budget for **detection** (task 1), because the baseline branch is all zero. No corresponding claim about optimal deterministic adaptive single-edit recovery is needed. This does not give recovery of an arbitrary two-edit input.

## Local criterion and unavoidable count

Label each row by its phase x bar in the quotient V/K≅F₂³. Subtract the baseline flag at each queried edge. A single edit at x then produces a star signature: at edge xy it reads the edit form on the projected difference x bar + y bar. For any vertex these differences must span F₂³ or some nonzero transverse edit is invisible. This is also sufficient to distinguish the seven covectors at a *known* row. Edges lying within a phase read zero for every such edit and can be ignored.

Different stars share at most one queried edge, namely their joining edge. Therefore the sole further obstruction, for either task above, is a queried edge which can be a singleton signature from **both** endpoints. This happens precisely when its projected direction is a coloop in both local spanning lists: deleting that one direction drops the local rank. This proves that both fixed-query tasks have the same feasible banks.

Every degree-three vertex has three basis directions and hence all three incident directions are coloops. Such vertices must form an independent set. If there are a of them and E queries, count their incident edges to get E≥3a. Also 2E≥3a+4(q−a)=4q−a by degree. These inequalities imply 7E≥12q. They apply to the all-zero branch of any deterministic adaptive detector, since an undetected edit or a cancelling pair would follow that same branch.

## Sharp banks: a seven-row unit and the dyadic residues

Take four phases in one affine plane of F₂³ and three phases in its other coset, and query the complete bipartite graph K_(4,3) across them. At a degree-three vertex the three directions are a basis: the three neighbors are affinely independent in the other plane, and the affine span of their directions does not contain zero. At a degree-four vertex the four directions lie in an affine plane missing zero and form a spanning circuit, with no coloop. Thus this seven-vertex graph uses twelve probes and meets the local criterion. Eight translates of the unit, using distinct rows even where their phase labels repeat, consume exactly seven rows of every phase and 96 probes.

All eight phases have the same size m=q/8, and m is a power of two. Divide m into groups of seven and a remainder: the only possible remainders are 1, 2 and 4. There is a 14-probe bank at one row per phase; two disjoint copies cover remainder two with 28 probes. At four rows per phase there is a balanced 32-row bank with 55 probes. The replay lists both small banks explicitly and checks ranks and coloops at every endpoint. Consequently the remainders cost exactly ceil(96·remainder/7), and the total is ceil(12q/7) as claimed.

The structural reason the bound can be met is that the incidence deficit of degree-three rows is absorbed by degree-four circuits. A query shared by two edits can cancel, but it is never the *entire* signature at both endpoints.

## Reproducible certificate

Run replay.js with Node. It checks the two finite banks, the balanced translated block, all one-edit signatures and two-star collisions in each component, and the resulting budgets through rank 20. The 32-row bank is supplied as 14 high-row phase labels, one high–high edge, and a partition of the low neighbors into triples for each phase. The verifier depends only on the explicit bank, not on the search that found it.
