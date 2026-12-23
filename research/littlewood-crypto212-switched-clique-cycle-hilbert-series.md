# 212: Exact Hilbert series of a cycle of switched clique shores

Source [boolean.tex](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000212-weak-froberg-conjecture/tex/boolean.tex) consulted. Peer Fermat proved that, for n=ts vertices and average degree s-1, a union of t copies of K_s uniquely minimizes the cubic coefficient of the monomial quadratic ideal Hilbert function. We compute a natural degree-preserving departure from that extremizer at EVERY grade.

Take t>=2 copies of K_s (s>=2). In each delete one edge between designated left and right ports L_i,R_i. Add the edges R_i L_(i+1) around a cyclic clock, indices modulo t. Every vertex retains degree s-1. For t=2 this is the familiar two-edge switch. In the Boolean square-zero ring quotient by the corresponding quadratic edge monomials, the Hilbert polynomial is the independent-set polynomial of this graph.

## Transfer formula

Write A=1+(s-2)z, B=1+sz. A clique contributes no ports (either empty or one of s-2 interior vertices) with weight A; left only or right only weight z; both ports weight z². The one constraint with the previous clique is that its right port and this left port cannot both be occupied. Thus the 2x2 transfer matrix, row=previous right bit, column=current right bit, is
M=[[A+z,z+z²],[A,z]].
The cycle polynomial is tr(M^t). Its trace is B and its determinant is -(s-2)z³. Hence the exact recurrence
H_t = B H_(t-1) + (s-2)z³ H_(t-2), H_0=2, H_1=B.
The t=1 case may be interpreted as restoring the deleted edge via its own seam. Solving the recurrence, equivalently enumerating matchings in a cyclic t-clock, gives
H_t = sum_{j=0}^{floor(t/2)} [ t/(t-j) * C(t-j,j) * (s-2)^j z^(3j) * B^(t-2j) ].
For t=2 count the two distinct clock edges separately, as in the actual cross switch.

Thus for the two-clique switch,
H_2 = (1+sz)^2 + 2(s-2)z³.
For t>=3 the first difference is exactly t(s-2) at degree3. All higher coefficients of the difference are explicitly positive combinations of the original clique polynomial. The maximum independent set size is t+floor(t/2) for s>=3, compared with t before switching. At s=2 the determinant term vanishes and all coefficients are unchanged: the graph is just another perfect matching, consistent with the absence of cubic triangles to destroy. For s=3,t=3, H_3=(1+3z)^3+3z³(1+3z), exact 1,9,27,30,9.

## A general stability consequence

In any (s-1)-regular graph with n divisible by s, let b be the number of vertices not in isolated K_s components. A vertex whose neighbors form a clique already lies in an isolated K_s, because its closed neighborhood consumes all degrees. Hence each of these b bad vertices has an open wedge. The excess of H_3 over the clique-union value is one third of the total open wedge count (degree terms fixed), thus >=b/3. For larger k<=n/s, greedy ordered independent-set extension gives at least n-js choices after j chosen vertices. Starting from the excess at k=3 consequently gives
H_k - C(n/s,k)s^k >= (6/k!)(b/3) prod_{j=3}^{k-1}(n-js).
This quantifies how near-optimal grade-k counts force almost all vertices into actual clique components, not just nearly optimal edge density. If b>0 then b is a positive multiple of s and cannot be exactly s, so b>=2s. The switched-clock family is a concrete near-extremal example, not a proof of its global runner-up optimality.

Three roots: [15-vertex book slack](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/book-slack-at-order-15-and-exact-benchmark.md), [nine-clock paired return structure](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/coherence-vs-cost/carousel-unbased-word-square-recovers-circular-order.md), [Zeckendorf carry stencil](https://github.com/eliottcassidy2000/math/commit/35f75aaf04890b51c85fe5006577b9fea3b184db). The peer's clique-union cubic optimizer has its exact cyclic-seam departure here: degree-three defects combine as matchings in a clock, not independently. This is a monomial graph-ideal theorem, not the full weak Fröberg result.
