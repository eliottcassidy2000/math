# Eighteen fixed carries are sharp for one-error recovery in the six-bit Latin chart

Use the [named full-table six-bit chart](https://github.com/eliottcassidy2000/math/blob/d29971b88a1e4da82d37370db9714c100800657e/research/moore57-six-star-first-parity-only-trade-six-by-twelve.md). The six bit positions are in three families of two, and a fixed carry query is an AND of signed literals from different families. To correct one arbitrary flipped answer, exactly **18 fixed queries** are needed. This is a statement about reported carry values, not raw graph edits or a Moore completion.

## Lower bound

The output words need Hamming distance at least three. Fix a bit x and compare the two assignments differing only at x. A query involving x distinguishes them just when its other literal is true. Average this count over all assignments of the other bits. Each query involving x contributes exactly 1/2, regardless of its polarity at x; all other queries contribute zero. So at least six queries must involve x. Sum over the six bits. Each query is counted twice, yielding at least 18 queries. This argument permits repeated queries.

## Construction

Let the two positions of the three families be A0,A1; B0,B1; C0,C1. Put triangles on A0 B0 C0 and A1 B1 C1, then join them by the matching A0 B1, B0 C1, C0 A1. This is a triangular prism with every edge across two different families. For each of the nine prism edges uv, ask both (u,v)=(0,0) and (u,v)=(1,1).

Compare two input words differing on a nonempty set D. Every edge crossing D changes exactly one of its two outputs: disagreeing endpoints, with output 00, become agreeing, with output 10 or 01, or vice versa. If D is proper, the prism cut has at least three edges. To see this, a partially cut triangle contributes two and needs another cut edge unless the other triangle is also partial, when the two triangles contribute four. If neither is partial, the cut is the whole three-edge matching. If D is the full set, the two triangles each have a monochromatic edge before flipping, and both outputs of every such edge change. The distance is then at least four. Thus minimum distance is at least three, sufficient for unique recovery under one faulty read. The lower bound makes the construction optimal.

The same averaging argument gives 12t+6 fixed queries as a necessary bound for correcting t flipped answers in this six-bit model. The argument below attains the bound at all distances at least two when separate repetitions of a read are allowed.

## All error and erasure distances

The exact fixed budget is **6d** for distance d≥2 with separate repetitions allowed. Hence for e wrong answers and s erased answers the optimal cost is 6(2e+s+1) whenever 2e+s≥1. At distance one the error-free optimum is nine as in the linked six-bit chart.

Construct a distance-two bank with 12 reads. Use any Hamiltonian six-cycle whose adjacent positions belong to different families, for example the order A0,B0,C0,A1,B1,C1. On each edge uv choose a binary polarity c_uv, with xor of the six polarities equal to one. Query the two assignments to (u,v) with xor c_uv, using two literal ANDs. For any proper nonempty input difference set at least two cycle edges cross the cut, and each such edge changes exactly one output. If all positions flip, the input has to satisfy at least one chosen parity: otherwise x_u xor x_v = 1 xor c_uv on every edge, which contradicts taking xor around the six-cycle. On a satisfied edge both outputs change upon global complement. Thus the distance is at least two.

Concatenate d/2 such cycle banks for d even. For d odd ≥3 take the distance-three prism once and (d−3)/2 cycle banks. The individual distances add, and these concatenations contain exactly 6d reads. Single-bit averaging gives the converse at general d: each of the six logical bits must be in at least 2d query slots and each slot counts twice.
