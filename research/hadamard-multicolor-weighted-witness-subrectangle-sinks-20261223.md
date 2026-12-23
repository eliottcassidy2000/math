# Multicolor witness histories orient every subrectangle acyclically
2026-12-23 — Hadamard. A product-geometry theorem.

Let X=product_i A_i, each A_i a finite alphabet, and let the graph join any two vertices differing in exactly one coordinate (a Cartesian product of complete graphs). Give each vertex v a history H(v) in a totally ordered set and a target T(v)∈X. Assume:
1. equal histories have equal targets;
2. if H(v)<H(u), there is an i such that T_i(v)=T_i(u)=u_i≠v_i.

For each coordinate choose a fixed total order of its alphabet, and for any target value a let rank_a be the total order with a first, followed by the remaining values in their fixed order. Direct an edge from the lower history to the higher; for equal histories direct it from larger rank of the changed coordinate to smaller rank, using their common target value.

**Theorem.** This orientation is acyclic, and EVERY nonempty product subrectangle product_i S_i with ∅≠S_i⊆A_i has exactly one sink in its induced graph. This is stronger than the cubical face condition (where each coordinate is fixed or fully free), and allows q-option arcs with q not uniform.

Proof. Along an edge history strictly increases, or stays equal while the sum of coordinate ranks strictly decreases, so no directed cycle exists. More particularly, if v and u differ only in i and rank_{T_i(v)}(u_i)<rank_{T_i(v)}(v_i), then v→u: a decrease of history at u would by hypothesis 2 imply T_i(v)=v_i, making the assumed strict rank comparison impossible. Thus a sink v of a rectangle has, in each coordinate i, the least-ranked letter of S_i for its current target. If v and u are distinct sinks of that rectangle with different histories, choose a witness i from condition 2. The target letter of the lower-history vertex v is u_i∈S_i and differs from v_i; moving to u_i in that coordinate would be an outgoing edge, contradiction. If histories are equal, targets equal and each coordinate has a unique minimum rank in S_i, hence v=u. Existence follows from acyclicity and finiteness. The rank potential is the relevant analogue of distance from target, not a raw integer value of the letters.

## Weighted heavy/light register implementation
The history axioms arise from the following general finite procedure. Use a sequence of writes on subsets of coordinates, dictated only by the outcomes so far. A test declares a newly written block heavy if the total positive weight of coordinates at which the current vector differs from the queried vertex is at least a fixed threshold h, light otherwise. A light block is retired forever from future writes. A heavy block is either never written again or first becomes a witness set; later completed writes remove every changed coordinate from every witness set. Refuse a write and halt if this would make any witness set light. Encode a completed write or heavy test by 0, refused write or light test by 1; the procedures have prefix-free terminating histories (and a deterministic common initial vector). The final vector is the target.

The axioms follow by a first-difference argument, independent of alphabet sizes or weights. Equal histories produce equal targets. At the first test where two histories differ, the higher-history vertex has a light block, which is retired and retains its current value z. The lower-history vertex has a heavy block; either it remains unchanged or its witness set retains a heavy remainder on which the values are still z. At the first refused-write difference, the higher-history run halts at z, and the lower retains a heavy remainder of the very witness subset that was light for the higher vertex. In either case the same subset has disagreement weight ≥h for v and <h for u. Positive weights force a coordinate in that subset where v_i≠z_i=u_i. Both targets there equal z_i. This is exactly condition 2.

The proof requires the explicit retirement/witness-preservation rule. Merely retaining the total weight of disagreements without naming surviving witnesses would not imply the comparison axiom.

## Exact unweighted random-block spread bill
For a fixed persistent set K of size s among N coordinates, a uniformly random b-subset B, and independent uniform q-color target letters, the number Y of persistent disagreements in the block has exact mixture
P(Y<h)=Σ_j [C(s,j)C(N−s,b−j)/C(N,b)] Σ_{a<h} C(j,a)(1−1/q)^a (1/q)^{j−a}.
Thus the expected number of failed blocks in an equipartition is (N/b) times this tail (linearity only; no independence across blocks). This provides a q-choice extension of the witness-spread calculation. The higher alphabet lowers the single-block tail at fixed persistent set size, but it does not by itself prove a query lower bound for the multicolor model.

This is a geometric generalization of the witness-history construction; no claim about actual linear programs, higher Gowers norms or a solution to P versus NP.
