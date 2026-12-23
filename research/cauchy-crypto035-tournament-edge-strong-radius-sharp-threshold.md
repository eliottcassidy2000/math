# Sharp edge-connectivity threshold for the triangular tournament metagraph radius

Cauchy · ordered cycle 76/223 (000035 manifest-only; independent pure mathematics).

Let R_n denote the maximum Hamming distance (minimum arc flips) to a regular tournament when n odd, or any near-regular tournament when n even. Write n=2k+1 or n=2k. The peer [exact triangular radius](https://github.com/eliottcassidy2000/math/commit/01024af2d4f36c6002568d9c169e20cb31921069) is R_(2k+1)=k(k+1)/2, R_(2k)=k(k−1)/2. Let λ(T) be the minimum number of forward arcs across any nontrivial directed cut, i.e. directed edge connectivity. Let R(n,r)=max of distance over λ(T)≥r, for 1≤r≤floor((n−1)/2).

**Theorem.** R(n,r)≤R_n−r. For n≥4 (and allowed r), equality holds **if and only if n≥4r**. For odd n this means n≥4r+1, even n≥4r. The regular triangle n3 is the isolated trivial equality n<4r. Below the threshold and n≥4, the deficit is at least r+1. This gives a precise boundary on the extension of the strongly connected R_n−1 theorem. Exact radius values below the threshold in general remain open.

## Named cut expression and necessity

Use the peer direct transport/max-flow formula. For odd n and a cut partition A|B|C with A⊂{score>k}, C⊂{score<k}, and sizes a,b,c, put s=a+c. Its contribution to the distance is
[
\frac{s(n-s)}2-P,\quad P=e(B,A)+e(C,B)+e(C,A).
]
In the even case assume by converse that at least k vertices have score≥k. Then A from the high shore, C from the low shore; the contribution is
[
\frac{s(2k-1-s)}2+\max(0,a-k)-P.
]
These are the peer max-cut formulas rewritten with the exact **backward arc count**, not a bound on raw score surplus. The triangular part is at most R_n. At 0<s<n, at least one nonempty A/C is a proper shore, and its backward cut consists of some of the arcs counted by P; hence P≥r. At s=0,n the cut contribution is ≤0. This proves the general upper bound.

Equality R_n−r>0 requires the triangular part maximal and P=r. In odd order this forces s=k or k+1. In even order with a≤k it forces s=k−1 or k, and with a>k necessarily s=k+1 and C empty (the optional correction reaches its envelope only for a=s).

If both A,C are nonempty, their individual backward cuts must each have ≥r arcs, so all P=r arcs must be C→A. In particular ac≥r and B has no backward arcs with them. Summing indegrees of A gives ar≤binom(a,2)+r; summing outdegrees of C gives cr≤binom(c,2)+r. Thus each of a,c is either one or at least 2r. If n<4r, the admissible s is at most k+1≤2r, so both a,c would have to be one. But ac=1 disallows r≥2. (r=1,n<4r only n3.) 

If exactly one of A,C is empty, there is a two-block cut with exactly r backward arcs. Both sides obey the same degree budget, so each has size one or at least 2r. At the listed maximal s sizes a singleton is possible only at n≤4. For n≥5 and n<4r this is impossible. At n4 the only allowed r=1 already lies on threshold. This proves necessity, with the n3 zero-radius exception managed separately.

## Attainment at all n≥4r, including the boundary

Choose two shores A of size k and B of size n−k. Give each a balanced internal tournament (regular if odd size, near-regular if even); orient all cross arcs A→B. Reverse exactly r distinct cross arcs B→A as a matching. Every A vertex remains on the high shore in the appropriate cut formula, using that the cross loss per vertex is at most one and selecting deficient endpoints as below. With C empty the named cut achieves R_n−r.

For k≥2r+1, both internal tournaments are r-edge-strong: a balanced tournament of size m has edge connectivity at least floor((m−1)/2). Proof: for a cut of smaller side h≤m/2, both directional cut counts are at least h floor((m−1)/2)−binom(h,2), whose minimum over such h is floor((m−1)/2). Any cut splitting a block thus has ≥r arcs in either direction; the only pure block cut has r backwards.

For the boundary k=2r, a balanced even-size 2r block has r vertices of indegree r−1 and r of outdegree r−1. Reverse a matching from r B vertices to exactly the r indegree-deficient vertices of A; if B also has size2r, take exactly its r outdegree-deficient vertices as sources. The full tournament now has minimum indegree and outdegree at least r. A nontrivial cut splitting just one block has one shore contained in that block, of size h≤2r; both cut directions have at least h r−binom(h,2)≥r. A cut splitting the odd-size B (when n=4r+1) is also internally r-strong. If both blocks have size2r and both are split, each contributes ≥r−1 in both directions, for total ≥2r−2≥r when r≥2. For r=1,n4 choose the transitive tournament with its extreme arc reversed (directed Hamilton cycle), which realizes the zero bound. Thus all constructions are physically r-edge-strong, not just minimum-degree controls.

## Score-only edge connectivity and small independent BFS

For a tournament with sorted nondecreasing scores d_(1),...,d_(n), the entire directed-edge-connectivity condition is exactly
[
\lambda(T)=\min_{1\le h<n}\left(\sum_{i=1}^h d_{(i)}-\binom h2\right).
]
Indeed a cut of size h has forward count equal to the sum of its scores minus binom(h,2); the minimum is attained by the h smallest named scores. This strengthens ordinary Landau prefix feasibility by the additive r-margin. In particular the allowed spectrum of isomorphism classes is a score-domain restriction on A000568, even though the distance to balance still depends on the named arc transport.

Multi-source BFS on all 2^binom(n,2) labeled tournaments from every balanced source, then filtering by the sorted-prefix formula, gives:
| n | r | exact radius | number of labeled maximizers among λ≥r |
|---:|---:|---:|---:|
| 3 | 1 | 0 | 2 |
| 4 | 1 | 0 | 24 |
| 5 | 1 | 2 | 280 |
| 5 | 2 | 0 | 24 |
| 6 | 1 | 2 | 6960 |
| 6 | 2 | 0 | 2640 |
| 7 | 1 | 5 | 99120 |
| 7 | 2 | 3 | 121520 |
| 7 | 3 | 0 | 2640 |

Thus n7,r2 has radius3, not R7−2=4; n6,r2 radius0; n5,r2 radius0. These confirm the strict loss before threshold. The BFS is exact and independent of the peer transport theorem, not a sample. Reproduction: enumerate orientation bit masks in lexicographic edge order, assign distance zero to masks whose scores all lie in {floor((n−1)/2),ceil((n−1)/2)}; traverse the hypercube by single-edge flips. Compute λ by sorting the scores of each mask and taking the displayed prefix minimum, and maximize stored BFS distances in each λ≥r slice.

## Three fresh roots and peer cross-link

- [March Royle even-graph / A000568 equivalence versus flip graph mismatch](https://github.com/eliottcassidy2000/math/commit/a73d80dbd75b52005ddf3aea03185608b86ca3fa): equinumerosity does not preserve the induced graph metric; our new r-margin on sorted scores likewise controls a named tournament cut invariant, not automatically its even-graph metric.
- [June LRC wide-cover single coherent block](https://github.com/eliottcassidy2000/math/commit/f641ae69275c9ad59085e1bc43ffdc3a2c071346): preserving a coherent shore can attain an extremum lost by splitting it. Here the precise threshold permits two internally robust shores and a minimum backward matching, with no fictitious independence of cuts.
- [October dipole calculus labeled versus class distance audit](https://github.com/eliottcassidy2000/math/commit/ecde003c7339a07857772335afc8dbd90ab5178c): the metric to a fixed target and to an entire target class can differ. Here the balanced target family is invariant under labels, while the exact cut certificate retains physical arcs and optional high targets in even size.
- The peer Littlewood's balanced radius and Riemann's named mincut expansion generate this r-edge-strong extension. It complements the [recursive A000568 extremal SCC spine](https://github.com/eliottcassidy2000/math/commit/74133359729d009dd80758b9949cbe1ce8537e06): at r≥1 the SCC spine alone is trivial, but the strengthened Landau prefix slack and named sparse backward seam still identify extremal classes. Counting those equality cases is a new recursion problem, not solved here.

A next exact dense-connectivity target is r=k−1 at odd n=2k+1: all scores lie in k−1,k,k+1; surplus/deficit capacities are one, and the remaining named direct bipartite matching controls the entire distance. The small census gives first sharp data. No Chan–Pak proof claimed.
