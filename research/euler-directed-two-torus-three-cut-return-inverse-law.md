# The first interior even endpoint has an exact inverse-order law

Refine the [two-torus Hamilton endpoint theorem](paley-directed-two-torus-hamilton-path-even-endpoint-and-deck-seam.md). For prime p≥5 and endpoint (2,p−3), let q count the x-increment choices in the p−1 complete trace-layer boundaries. The Hamilton path exists for these choices exactly when
```
q ≠ 0 and the representative of q^(-1) lies in [1,(p−1)/2].
```
There are therefore exactly (p−1)/2 eligible values of q, though their binomial weights differ. The exact path count is
```
sum_{a=1}^{(p−1)/2} binom(p−1, a^(-1) mod p).
```
Every contributing path uses pq+2 x-steps, since the complete boundaries contribute p each and the last partial one contributes two. This refines the count to the full directional inventory. At p=5 the eligible q are 1,3: eight paths in total, four each with 7 or 17 x-steps. The one-seam lift with a₁/a₃=2 consequently gives 200 cycles for the named translation subgroup there, with equally many in its two directional inventories.

## Cut only at the marks

For any k and q≠0, let C_q be the cyclic order on {0,…,k} inherited from translation by q. Compress the p-cycle of T_q into the arcs between consecutive marks. Under M_k T_q the same arcs are traversed, but their arrival at a mark is followed by applying M_k=(0 1 … k). Thus the first return on the marked points is exactly M_k C_q, and every orbit meets a mark: outside them the map is simply translation. In particular the full p-site return is one cycle iff the (k+1)-site product is one cycle. The order C_q comes from sorting the residues i q^(-1) mod p for 0≤i≤k.

At k=2 the two possible mark orders are M_2 and M_2^(-1). The first gives M_2², one cycle; the other gives the identity, three cycles. With a=q^(-1) represented positive, the first order occurs iff a precedes 2a mod p, which is exactly 2a<p. For q=0, the full return is M_2 alone, a Hamilton return only if p=3; in fact at p=3 this contributes the extra q=0 choice with weight one. This boundary case is not the interior endpoint (2,p−3).

The reduction retains the order of named cuts, not merely their number. This is for Hamilton paths of the directed torus and the specified deck lifts, not for full tournaments.
