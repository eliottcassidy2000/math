# The five-vertex tiling square, the wedge, and the timed aliquot decoder

Based on the [actual aliquot-20 clock](../aliquot20_base9_tournament_phase_decoder_20261209/README.md), [four-node shadow of twenty line reports](../signed_proper_divisor_dyadic_boundary_20261209/TREE_AND_MATRICES.md), and the [matrix–tiling dictionary](../quarter_traces_matrix_tiling_transport_20261209/SQUARE_AND_PRODUCT.md).

## Why the 8×8 phase board and the 4×4 matrix are different

With five tournament vertices and a named Hamilton path there are six free arcs, so 64 tilings. A single tiling fills **six strict-triangle cells** in a 4×4 matrix. Two tilings fill its two strict triangles; the four diagonal bits are separate or fixed. The 8×8 board below is different: each of its 64 whole cells is an **address for a complete tiling**. Its four 4×4 quadrants are exact quarters of the address space.

Label the six arcs in lexicographic order 0,...,5. Path reflection exchanges 0↔5, 1↔4 and fixes 2,3. Use row bits (0,1,2) and column bits (5,4,3), written from low to high. Then reflection is transposition *within each quadrant*, leaving both quadrant bits fixed. Complement of the six arcs is central inversion of the whole 8×8 board. It pairs opposite quadrants. Thus the complement-and-reflection line quotient has exactly
\[
 2\binom{4+1}{2}=20
\]
reports: two opposite-quadrant pairs, each with a triangular 4×4 address. This derives twenty directly from the gluing. Assigning arithmetic addresses in this order is an explicit reindexing from the earlier pure lexicographic phase chart.

The ordinary 1/8 wedge folds x,y by f(x)=min(x,7−x) and sorts the two folded coordinates. That gives ten reports, six of fiber size eight and four of size four. The genuine converse-merged tournament metagraph also has ten nodes at order five, but its tiling fiber sizes are 1,1,2,3,5,9,9,10,11,13. The numerical equality cannot be a quotient identification: even the fiber sizes disagree. There are three actual quotients here: 20 reflected line reports, 10 geometric wedge points, and 10 tournament nodes.

## The aliquot clock restores the missing high bit

Write Q=2^k, M=Q², and w=x+Qy, 0≤x,y<Q. Put F(w)=9w−21 modulo M. These are the exact normalized aliquot-20 addresses: for p=1+8r prime, \(s(20p)/16=4+11r\); multiplying its source residue by 9 gives F. Actual prime witnesses for a residue exist by the progression fact cited in the prior note, but a return uses residues, not multiplication of primes into primes. Denote the dihedral wedge report by W(w)=the two-element multiset {f_Q(x),f_Q(y)} where f_Q(i)=min(i,Q−1−i).

For k≥3 a **quarter-cycle** delay is the pure backward column shift \(F^{M/4}(w)=w-M/4\bmod M\). This follows from
\[
 F^t(w)-w=\frac{9^t-1}{8}(8w-21),\qquad
 \frac{9^{2^j}-1}{8\cdot2^j}\equiv1\bmod4 .
\]
The identity mod four follows by squaring, multiplying each time by (9^(2^j)+1)/2≡1 mod4.

Take W before and after this delay. The common multiset entry is f_Q(x) because \(f_Q(y-Q/4)\ne f_Q(y)\): equality would require either no shift or \(2y\) equal to an odd residue. The ordered pair of y-readings then determines y exactly, because the two candidate y's are reflections and the shift is neither zero nor a half-turn. In particular **two polls recover the original high bit** \(1_{y\ge Q/2}\), even though either wedge alone loses it. Only reflection of x remains.

At Q=8 a direct sweep of all pairs of fixed delays shows the best two full-address polls distinguish 53 of 64 addresses (up to shifting the time origin); three do recover all 64, at delays 0,5,16. The bit alone needs just the two quarter-separated polls. At k≥5 there is even an all-order two-poll full decoder: let t=M/16. Then \(9^t\equiv1+M/2\bmod M\), and
\[
 F^{M/16}(w)=w+sM/16+(M/2)(x\bmod2)\bmod M
\]
for a fixed odd s. Thus x is unchanged and y is shifted by \(d+(Q/2)(x\bmod2)\), \(d=sQ/16\). Both shifts are even, nonzero, and preserve a unique common multiseted x reading. To distinguish the four candidate reflected x,y choices, note that reflecting x flips its parity and thus adds Q/2 to the y shift. Equal folded final y's on distinct candidates would require 2y equal to an odd residue, \(2d=0\), or \(2d+Q/2=0\bmod Q\). All are impossible since s is odd. This proves exact recovery, not a correlation seen only on one board.

For the RH residue mentioned in the request, this is a **change of observer**: when \(D(n)\) is the specified integer difference, put \(w=D(n)\bmod M(n)\), with M(n) the first power of four above 2^20 n^(3/2). The criterion's high bit is exactly the recovered y-half. The second poll is a designed arithmetic shift of that same residue, **not** a claim that advancing n in the prime sum makes D(n) follow the aliquot clock. The decoder does not prove the bit vanishes.
