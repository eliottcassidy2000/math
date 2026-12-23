# Binary tournament local comparison code: exact 4→5 one-lie/two-lie threshold

Cycle 136/223 · 000121 (manifest only; independent graph parity). Scalar real probes from 120 are not literal bits. In a tournament sign matrix, all absolute arc values already equal one; a local probe sharing one vertex reads a *single* relative bit, and its fault budget has a sharp 4→5 transition.

Let r≥3 vertices, d=binom(r,2) arc-sign variables x_e∈F₂ representing orientation relative to a reference. Recover up to simultaneous complement. Allowed single-read comparisons are x_e+x_f for distinct arcs e,f sharing a vertex. This is exactly a local skew magnitude test |e_iᵀK(e_j+e_k)|²∈{0,4}, after known reference sign corrections. Thus comparison graph is a selected subgraph H of the line graph L(K_r), with d variable sites, no repeated physical comparison.

**Exact fixed criterion.** Correcting t arbitrary wrong bits and u known erased bits is possible iff the minimum nontrivial edge cut of H is ≥2t+u+1. This is an elementary parity-code distance statement: two assignments modulo simultaneous sign differ on subset S of variables, and their response difference is exactly the cut δ_H(S). Distinct assignments have minimum Hamming distance λ(H). Standard nearest-compatible decoding of a finite set yields the criterion; if distance≤2t+u, erase up to u differences and split the rest into two conflicting t-error transcripts. No secrecy assertion is involved.

Without faults the optimal count is d−1, a spanning tree, exactly information lower bound; reconstruct signs relative to any arc by transporting along the tree. Keeping the complete local line graph gives λ=2r−4. Direct proof: subset F of edges of K_r has boundary in L(K_r) of size Σ_i d_F(i)(r−1−d_F(i)). A nonempty proper edge set has at least two vertices with 0<d_F(i)<r−1: if at most one, any full and empty vertices would contradict the edge between them, and if all others had the same extreme degree, the remaining vertex would too. Each mixed vertex contributes at least r−2. A singleton edge attains 2r−4. Therefore all local no-reread comparisons can correct at most r−3 wrong bits or 2r−5 erasures; mixed condition 2t+u≤2r−5. In particular r=4 corrects one lie, r=5 corrects two lies, and r=4 cannot correct two even with all its local comparisons. This is a genuine dimensional threshold.

## Exact budget for every admissible fault distance at r=4,5
If required distance is h≥2, minimum degree h forces at least ceil(dh/2) comparisons. For r=4 (d6) every h=1,2,3,4 achieves respectively 5,6,9,12. For r=5 (d10) every h=1,...,6 achieves respectively 9,10,15,20,25,30. Here are explicit graph witnesses, using arc labels in lexicographic (i,j), i<j order:

r4:
 Hamilton cycle C=[0,1,2,4,3,5].
 Opposite matching M=[(0,4),(1,3),(2,5)].
r5:
 Hamilton cycle C=[0,1,2,3,6,4,7,5,9,8].
 Opposite matching M=[(0,4),(1,7),(2,5),(3,9),(6,8)].
 Disjoint second Hamilton cycle D=[0,2,7,8,3,1,4,5,6,9].

All consecutive cyclic labels and all matching pairs are incident arcs (directly check lex labels). The matching connects positions d/2 apart on C. Cycle plus opposite matching has edge-connectivity3: a cut crosses at least two cycle edges, and if exactly two then one side is a proper consecutive interval, which cannot be invariant under half-turn, so a matching edge crosses as well. Union with a disjoint Hamilton cycle raises every cut by at least two. Thus h=1 take C minus one edge; h=2 take C; h=3 take C+M; for r5 h=4 take C+D, h=5 take C+M+D. Largest h uses entire line graph. Edge counts meet elementary lower bounds. No computational search necessary to verify the witnesses.

This gives in particular:
- r4 one lie fixed9, up to3 erasures fixed12 for three erasures;
- r5 one lie fixed15, two lies fixed25; one lie plus one erasure fixed20.
The r4/r5 comparison counts are not the same as full-form or real scalar probe numbers in previous passes; this theorem genuinely prices one-bit local arc comparisons with no reread.

Historical roots: [adaptive tournament triangle one-lie and erasure budgets](https://github.com/eliottcassidy2000/math/commit/ea9cc9df03d3834ef839010459732ad46a1aee32), [line-graph star matching selectors](https://github.com/eliottcassidy2000/math/commit/3ef1630bc32ffdfb87061e05d4559e5f164527e8), [metagraph Petersen/Johnson nonedge geometry](https://github.com/eliottcassidy2000/math/commit/a676d2c3fe9b35bfe1d268d50ab8a6167d3b7f61). It connects binary tournament slots to a literal line-graph cut budget. Next natural target is adaptive one-lie local parity: fixed r5 cost15, information lower bound13, so a real gap remains.
