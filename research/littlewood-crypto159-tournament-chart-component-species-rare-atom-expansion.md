# Exact component species and second-order rare-atom expansion

Ordered session 200/223 · directory 000159-rank-method-barrier (manifest-only scope). Independent refinement of 158, linking the pairing clock to exponential generating functions and the recursive tournament metagraph.

Fix first partition into k named b-blocks. Let M_j=(bj)!/((b!)^j j!) be the number of balanced partitions on j first blocks; let A_j=M_j^(t−1) count tuples of further charts. Let C_j count those tuples whose union with the first partition is connected. Restriction to connected components is unique, and chart assignments on distinct components are independent. The exponential formula gives formal series
Σ_{j≥0} A_j z^j/j! = exp(Σ_{j≥1} C_j z^j/j!).
Here A_0=1,C_1=1. Thus the exact fibre histogram is
number of tuples with c components = k! [z^k] (Σ_{j≥1} C_j z^j/j!)^c / c!,
and the cardinality at that histogram bin is 2^binom(c,2). This is an exact recursion, not a random independence approximation; components are independent only after named first blocks are assigned.

Set Q=C₂=M₂^(t−1)−1, R=C₃=M₃^(t−1)−3Q−1. The first two Laurent corrections to the rare identical-chart atom are
E F · M_k^(t−1) / 2^binom(k,2)
= 1 + binom(k,2) Q·2^(−k+1)
+ [binom(k,3)R+3 binom(k,4)Q²]·2^(−2k+3)
+ O(k^B 2^(−3k)),
for some fixed B depending on b,t. Indeed deficit1 means a single two-block connected component; deficit2 means a single three-block component or two two-block components (three pairings per chosen 4 blocks). The weights follow exactly from the triangular dimension drop. For the tail d≥3, 158 bounded tuple counts by exp(O(d log k)); after subtracting the quadratic bit tariff the exponent is convex in d, so the maximum on d=3,...,k−1 is at an endpoint. The d=3 endpoint gives O(k^B 2^(−3k)), absorbing the k summands, and the other endpoint is exp(−Ω(k²)). This proves the expansion.

For b=t=2, Q=2, R=8 and the connected component coefficients are C_j=2^(j−1)(j−1)!, recovering the exact alternating-cycle component polynomial. For b=3,t=2, Q=9 (ten possible partitions of six vertices minus the original). For b=5,t=2, Q=125 (126 partitions of ten vertices minus original). This is a particularly sharp echo of the old 3³=27 vs 5³=125 Moore motif: the 5-block collision seam really has 125 nontrivial two-block partitions, not just a coincidental modulus. The 3-block counterpart has nine, not 27, so the exact degree dependence is central binomial rather than cubic.

Roots: the old 125 Moore/Pollock shell, Petersen pairing/return excursion, and recursive tournament fibre species. It does not establish a new Moore graph or a global conjecture.