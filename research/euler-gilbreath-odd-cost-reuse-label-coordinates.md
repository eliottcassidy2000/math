# Reuse the odd-distance label bank across all grounded wall components

In the [sharp odd-distance dual compiler](gilbreath-odd-distance-tjoin-sharp-dual-label-compiler-million-depth.md), let the primal graph be a wedge (one-vertex union) of its edge-disjoint grounded blocks, counting a primal loop as its own block. For block j let r_j be its cycle-space dimension, and suppose its face-pair label construction uses b_j binary coordinates and attains the minimum T-join surcharge τ_j. Then at odd distance d=2h+1≥3 one can achieve the same optimal physical cost
```
dL + Σ_j τ_j
```
using at most
```
h Σ_j(r_j+1) + max_j b_j
```
fixed queries, rather than h Σ_j(r_j+1)+Σ_j b_j. Ignore blocks of cycle dimension zero. This is an upper bound on query count at optimal physical cost, not a proof that the bound is best.

**Construction.** Keep the h face-bank copies on each block separate. Pad all local label words by zero bits to the largest b_j. For each label coordinate, replace the separate local read rows by their XOR across blocks. The physical cost is unchanged because the edge supports of different blocks are disjoint. Every merged query is still cut-invariant.

For a visible error translation, form its local even face syndromes. If at least two local syndromes are nonzero, the face portion already supplies at least 4h nonzero answers, which is at least 2h+1. Similarly a single local syndrome of weight four or greater is already safe. The sole outstanding case is just one nonzero local syndrome, supported on two faces of its block. All other blocks then contribute zero to every merged label query, so its two distinct face labels still give at least one new nonzero answer. This proves the claimed distance. The minimum T-join cost is additive because after restricting an odd-degree certificate to each block, parity at its single shared ground is forced by parity at all its other vertices.

The separation matters: naively merging every face read across blocks would lose the guaranteed contribution from two separate altered blocks. Only reuse the extra label coordinates, not the repeat protections that first distinguish which blocks are nonzero. A primal loop can be handled as a rank-one block with two identical face reads and one label bit; its label coordinate can be shared just like any other. Thus even many isolated loops need not each have a separate extra odd-distance query. No assumption about physical prime signs or an infinite Gilbreath theorem is used.
