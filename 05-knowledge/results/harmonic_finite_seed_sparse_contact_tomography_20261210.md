# Sparse finite contact tomography needs logarithmic precision, not an address tower

December 10, 2026. Euler's derivative-at-zero readout recovers a rooted contact by complementary seed sets; Kaczynski's single-pattern code can put every root's incidence into a very fine digit register. Here is a different tradeoff: adapt the seed sets, keep just one fixed small thinning level, and use only logarithmic precision and a number of probes proportional to contacts actually present.

Consider a finite labelled simple hypergraph on \(n\) vertices with \(M\) edges of sizes \(2,\ldots,r\). Suppose only an upper bound \(M_0\ge M\) is known. A probe chooses a deterministic seed set \(S\); at root \(v\) the root itself is excluded from seeds, and one reads the probability \(R_v(c,S)\) that its retained component hits \(S\). Each hyperedge is retained independently with the same known probability \(c\). Then all edges can be recovered using a single choice
\[
 c=\frac{1}{16\max(1,M_0)^2},
\]
absolute error at most \(c/8\) in each probability, and at most
\[
 1+M\bigl[1+(r-1)\lceil\log_2 n\rceil\bigr]
\]
additional adaptive seed probes up to a harmless \(O(M)\) additive count. With a full vector readout per probe no repetition over roots is needed for the initial degree measurement. The needed accuracy is \(O(\log(2M_0))\) binary places, in contrast to a single subset-address expansion. This is a readout oracle statement, not a claim about the number of random Monte Carlo draws needed to estimate those probabilities.

## Stable conversion to an integer oracle

Let \(A_v(S)\) count the edges that contain \(v\) and meet \(S\setminus\{v\}\). A hit using one retained edge is exactly the union of the events for those eligible edges. Its probability lies between \(c A_v(S)-\binom{M}{2}c^2\) and \(c A_v(S)\). Any other hit needs at least two retained edges, whose probability is at most \(\binom{M}{2}c^2\). Therefore
\[
 |R_v(c,S)-c A_v(S)|\le\binom M2 c^2.
\]
The chosen error and \(c\) make rounding the noisy \(R_v(c,S)/c\) to the nearest integer recover \(A_v(S)\) exactly. A probe with \(S=V\), excluding the root at each readout, gives every degree. Now for \(U\subseteq V\setminus\{v\}\), the complementary seed set \(S=V\setminus(U\cup\{v\})\) gives
\[
 N_v(U)=\deg(v)-A_v(S)=\#\{e:v\in e,\ e\setminus\{v\}\subseteq U\}.
\]
Subtract the contributions of already discovered edges; this retains an exact monotone test for at least one unseen edge contained in \(U\cup\{v\}\).

## Adaptive search for a single new edge

Pick a root \(v\) with positive remaining degree. Maintain a set \(F\) of forced vertices other than \(v\), and an ordered list \(L\) of possible additional vertices. At the start \(F=\varnothing\) and \(L=V\setminus\{v\}\). Require that some unseen edge's nonroot vertices are contained in \(F\cup L\), and that all such witnesses contain \(F\). If the oracle is positive already at \(F\), output \(F\cup\{v\}\). Otherwise binary search for the least prefix of \(L\) whose union with \(F\) makes the test positive. The last vertex in that prefix belongs to every witness in that restricted universe: dropping it would give a shorter positive prefix. Move it to \(F\), keep only the preceding prefix as the new \(L\), and repeat. This preserves both invariants. There are at most \(r-1\) rounds because an edge has at most that many nonroot vertices. Each round costs at most \(\lceil\log_2 n\rceil\) tests plus a test at \(F\). Upon finding an edge update all degrees and the stored list. An edge is never rediscovered since it is subtracted from all subsequent containment counts. This proves the stated query scaling.

For perspective, at a single marked root with exactly one contact of size \(r-1\) outside that root, deterministic exact containment probes need at least \(\log_2\binom{n-1}{r-1}\) bits, and for fixed \(r\) the algorithm meets this order. For \(d\) unknown contacts among \(N\) allowable sets, the corresponding basic oracle lower bound is \(\log\binom{N}{d}/\log(d+1)\) queries because each integer count can return only \(d+1\) values. The result is not that arithmetic relations have fewer bits; it is that low numerical precision suffices when the perspective changes in response to what has already been learned.
