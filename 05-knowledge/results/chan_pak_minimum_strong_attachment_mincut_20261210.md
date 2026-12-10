# Minimum strong attachment is an exact min-cut, after only one- and two-label probes

December 10, 2026. Combines the [even-path attachment cut](https://github.com/eliottcassidy2000/math/commit/61bf3da9fa9a2027c2aac842e1768f36a9000ae4) with [single-exponential fixed-outlier counting](https://app.slack.com/archives/C0CR5PHT4LR/p1796897099818649). The hard-looking search over every attachment word has an efficient minimum, even when particular comparisons must be kept. The entire directed path-weight matrix is not needed: precisely its unordered pair weights and divergence determine all cuts.

Let \(T_U\) add a vertex v to T, beaten exactly by the old vertices in U. Put \(f(U)=(H(T_U)-H(T))/2\). The nonnegative cut representation gives
\[
 f(U)=\sum_{i\in U,\ j\notin U}C_{ij},\qquad
 C_{ij}=\sum_{\substack{P:j\rightsquigarrow i\\|P|\ {\rm even}}}H(T-V(P)).
\]
Here a path's order is its number of vertices, and \(H(\emptyset)=1\).

## What the small probes recover, and what they deliberately forget

For \(i\ne j\), read
\[
 d_i=f(\{i\}),\qquad w_{ij}=f(\{i\})+f(\{j\})-f(\{i,j\}),\qquad
 \beta_i=2d_i-\sum_{j\ne i}w_{ij}.
\]
These are exactly \(d_i=\sum_jC_{ij}\), \(w_{ij}=C_{ij}+C_{ji}\ge0\), and \(\beta_i=\sum_j(C_{ij}-C_{ji})\). The complete identity is
\[
 2f(U)=\sum_{i\in U,j\notin U}w_{ij}+\sum_{i\in U}\beta_i.
\]
Consequently
\[
 f(U)+f(U^c)=\sum_{i\in U,j\notin U}w_{ij},\qquad
 f(U)-f(U^c)=\sum_{i\in U}\beta_i .
\]
For general directed weighted boards, two boards have identical complete cut functions iff their difference is skew with zero row sums. This follows by reading \(w,\beta\) from the tiny cuts exactly as above. It cleanly complements the tournament arc circulation clock: a whole circulation can be kept by that clock, whereas the attachment cut deliberately kills it and reads the divergence. Also \(\sum_{i<j} f(\{i,j\})=(n-2)\sum_i f(\{i\})\), so one pair probe is redundant if n is at least two.

## Minimum under any set of pinned attachment comparisons

Build an undirected edge of capacity \(w_{ij}\) for each pair (or the equivalent two opposing arcs). Use source and sink terminals. If \(\beta_i\ge0\) add capacity \(\beta_i\) from i to the sink. If \(\beta_i<0\) add \(-\beta_i\) from the source to i. With U the source-side old vertices, the cut cost equals \(2f(U)-\sum_{\beta_i<0}\beta_i\), differing by a known constant only. To pin a comparison, force its vertex to the designated side by a terminal arc larger than all finite capacities combined. Hence a min-cut gives the exact least H of an extension consistent with the pins, and recovers an attaining attachment.

For a **strong** extension, let \(C_{\rm first}\) and \(C_{\rm last}\) be the source and sink strong components of T (the same component if T is strong). It is necessary and sufficient to have
\[
     C_{\rm first}\cap U^c\ne\emptyset,\qquad C_{\rm last}\cap U\ne\emptyset.
\]
Necessity follows since the first component has no incoming old arc from other components and the last has no outgoing old arc to others. Conversely every old vertex can reach a chosen member of the last component beating v, and v can reach every old vertex through a chosen member of the first component it beats. Thus try one pair of pins \(x\in C_{\rm first}\cap U^c,\ y\in C_{\rm last}\cap U\), over at most \(n^2\) choices, discarding incompatible pins. This yields the smallest strong one-vertex child. If no pair can be pinned (e.g. a one-vertex parent), there is no such child.

There is also a sharp characterization of zero increment without pinning: \(H(T_U)=H(T)\) iff U is a prefix of the ordered strong components. In fact for any old arc \(j\to i\), the two-vertex path gives \(C_{ij}\ge H(T-\{i,j\})\ge1\); a zero cut therefore admits no arc from the complementary side into U. Conversely if U dominates its complement, no directed path from the complement can enter U at all, so its attachment cut is zero. This means the count is unchanged precisely when v is inserted as a singleton component into the old component order.

## Complexity in the transitive-deletion parameter

All pair capacities, unary terms and the baseline are obtained with \(O(n^2)\) exact H evaluations, each from an attachment with one or two pinned incoming labels (all other comparisons from v are fixed the other way), plus the parent count. If T has a given transitive deletion set of size k, every probe board has such a set of size \(k+1\), by adding the newcomer to it. The available exact counter therefore computes the capacities in \(2^{O(k)}\operatorname{poly}(n)\) time. Cut capacities have polynomial bit length, and the additional max-flow computations are polynomial. A deletion set can also be found by the elementary triangle branching procedure if only its size bound is given.

This optimizes the bottom of the one-vertex extension spectrum, and gives all zero cuts. It is not an algorithm for attaining an arbitrary prescribed interior cut weight, such as simultaneously finding the cuts for \(2H-1\) and \(2H+1\).
