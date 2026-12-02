# Sharper degree-57 Moore crossing bounds

If \(G\) is a degree-57 diameter-two Moore graph, then
\[
145319410\le \operatorname{cr}(G)\le508394972.
\]
These improve both ends of the [previous interval](../moore_crossing_routing_20261202/README.md), 135702530–535228023. Neither bound presumes a tournament encoding or supplies a nonexistence proof.

## Lower bound: two layers of parity cancellation

Put \(n=3250,m=92625,d=57,N=\binom n2,T=N-m\). Use the earlier drawing of \(K_n\) routed through an optimal drawing of \(G\) by unique paths of length at most two. Inside host crossing boxes the parallel lanes cross exactly once per pair, so host edges whose bundles cross a given route contribute by XOR. Vertex disks account for at most \(L=3250\cdot1892856\) further crossing points, as in the earlier note. Use the theorem \(\operatorname{iocr}(K_n)=Z(n)\) of [Schaefer–Štefankovič](https://arxiv.org/abs/2611.21516), not an assumption that one can always uncross adjacent edges. Put \(H=Z(3250)=1738937382000\).

For any set \(S\) of \(s\) host edges, with local degrees \(t_v\), exactly
\[
M(S)=s+\sum_v t_v(d-t_v)=(2d-1)s-\sum_v t_v(t_v-1)
\]
routes use an odd number of edges from \(S\): single-edge routes give \(s\), and two-edge routes are the unordered wedges with one edge in \(S\), counted uniquely by their middle vertex. If \(t_v\) can be nonzero on at most \(V\) vertices, convexity for integers gives \(M(S)\le F_V(s)\), where
\[
q=\lfloor 2s/V\rfloor,\quad
F_V(s)=(2d-1)s - Vq(q-1)-2q(2s-Vq).
\]
For real \(s\) this gives the concave piecewise-linear interpolation, permitting Jensen's inequality.

Let \(C\) be the number of host crossing points (in a good minimum drawing each pair crosses at most once and there are no adjacent crossings). For each host edge \(f\), take \(S\) to be the set of edges crossing \(f\). Neither endpoint of \(f\) supports \(S\). Summing \(M(S)\) over all \(f\), Jensen bounds the total by \(A=mF_{n-2}(2C/m)\). For each \(K_n\) route \(P\), write \(s_P\) for the number of host edges crossing it oddly in crossing boxes. The total over all first-level routes is thus at most \(A\); the direct routes alone contribute exactly \(2C\). For each fixed \(P\), the number of other routes crossing \(P\) oddly in boxes is \(M(S_P)\). On direct routes their total is at most \(A\). On length-two routes the middle vertex cannot support \(S_P\); their total is at most \(TF_{n-1}((A-2C)/T)\) by a second Jensen step. The latter substitution uses that \(F_{n-1}\) is increasing on the relevant interval, including every \(C\le145319410\) and \(0\le s\le (A-2C)/T\). These averages are below 6,500 so the slopes \(113-4q\) are positive. The \(A-2C\) bound is also increasing in this range. A pair of complete-graph edges counted in independent odd crossings for the full drawing is either odd in the boxes, or has at least one crossing in a vertex disk. Therefore
\[
H\le L+\tfrac12\{A+TF_{n-1}((A-2C)/T)\}.
\]
At \(C=145319409\), twice the right side minus twice the left is \(-2094\); at the next integer it is \(19940\). This rules out every smaller \(C\), not just the tested integer.

## Upper bound: pack paths before booking the remaining edges

First partition \(G\) into 812 induced four-vertex paths and one edge. The Moore spectrum \(57,7,-8\) yields \(|\delta(S)|\ge50|S|(3250-|S|)/3250\): decompose \(\mathbf1_S\) into its constant part and its orthogonal part and use Laplacian eigenvalues 50 and 65. All proper nonempty cuts have size at least 57, by singleton cuts and the bound for smaller side at least two. For any vertex set \(S\), each odd component of \(G-S\) has at least 57 edges to \(S\) (the \(S=\varnothing\) case is empty because \(G\) is connected of even order), and \(S\) can supply at most \(57|S|\). Tutte's theorem gives a perfect matching.

Contract the 1625 matching edges. The resulting \(112\)-regular graph \(J\) is simple: parallel edges would make a triangle or square in \(G\). Every nontrivial cut has at least 112 edges: singleton cuts are exact and otherwise the original cut has smaller side at least 4, so the spectral bound exceeds 112. Delete any chosen vertex \(b\) of \(J\). For each \(S\subset V(J-b)\), the odd components of \(J-b-S\) each send at least 112 edges to \(S\cup\{b\}\), hence there are at most \(|S|+1\). Their number has parity \(|S|\) because \(J-b\) has even order. Tutte yields a perfect matching of \(J-b\). Uncontracting gives the paths, with no extra internal edges by girth.

Put the 813 blocks in a uniform random order around a circular two-page book. Independently reverse each path's order with probability \(1/2\). All 2437 internal edges join consecutive spine vertices and can be crossing-free. The other \(E=90188\) edges follow the base two-page rule of [de Klerk–Pasechnik–Salazar, §5.1](https://arxiv.org/html/1207.5701#S5.SS1): the page of an edge between blocks with labels \(i,j\) uses \(i+j\bmod813\), split into two consecutive groups of 407 and 406 classes. For four distinct blocks the probability of crossing is \(p=Z(813)/(3\binom{813}4)=6759306225/54207884745\). Two edges with exactly one shared block and disjoint actual endpoints cross with conditional probability \(1/2\) given their page agrees, by the random reversal at that block. The page agrees with probability at most \(1/2\): for each label \(i\), among 812 other labels the two page counts either tie or differ by two, and two distinct samples without replacement fall in the same page with probability at most \(1/2\). The resulting probability is at most \(1/4\). With two shared blocks disjoint edges cross with probability \(1/2\) by the independent reversals. Arcs in each page can realize the alternating-endpoint rule with at most one crossing per pair.

There are \(D=\binom E2-812(2\binom{56}2+2\binom{55}2)-2\binom{56}2=4061976898\) pairs of disjoint external edges. There are \(P=812(56^2+55^2+4\cdot56\cdot55)+56^2=15009708\) shared block incidences for these pairs. Let \(Q\) be the number of such pairs sharing two blocks. There are at most four edges between any two blocks. For two four-vertex paths, otherwise their union would contain an eight-vertex graph with 11 edges, which is impossible: \(\sum_v\binom{\deg v}2\ge20\) at degree sum 22, while girth five bounds it by \(\binom82-11=17\). If a block is the one edge, no vertex can be joined to both its endpoints, giving at most four contacts anyway. Thus \(Q\le 3E/2=135282\) by charging at most three partners per external edge. The expected number is at most
\[
p(D-P+Q)+(P-2Q)/4+Q/2=p(D-P+Q)+P/4.
\]
Taking the floor after inserting the upper bound for \(Q\) gives 508394972. This is a drawing *scheme* for any graph satisfying the hypotheses, not a claimed drawing of a known degree-57 example.
