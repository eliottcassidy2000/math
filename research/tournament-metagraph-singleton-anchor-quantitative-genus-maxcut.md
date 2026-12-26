# Sparse singleton score anchors: logarithmic-over-linear genus error and a MaxCut obstruction

2026-12-26. A quantitative strengthening of the compatible score-frame proof, with an independent Fourier obstruction to exact parity descent. Let M_n be the simple one-arc-flip graph of unlabeled n-vertex tournaments, m=binom(n,2), V_0=2^m/n!, and V,E its vertex and edge counts.

**Theorem.** The orientable genus satisfies
[
g(M_n)=\frac{mV_0}{8}\left(1+O(\frac{\log n}{n})\right).
]
Moreover if \(\delta_n=1-\operatorname{MaxCut}(M_n)/E\), then
[
\frac{\lfloor n/2\rfloor}{m}-O(\operatorname{poly}(n)2^{-n/2})
\le \delta_n\le O(\log n/n).
]
In particular, the obstruction to exact cube parity is not exponentially sparse, even though a compatible rotation system puts almost all darts in square faces. Neither statement asserts exact quadrangulation.

## 1. A small stable frame with a much smaller failure probability

Take a uniform labeled tournament, X~Bin(n-1,1/2), and the least integer t with Pr(X>=t)<=200 log(n)/n (natural log). Write p=Pr(X>=t). Then p~200 log(n)/n and uniformly for bounded j,
[
\Pr(X\ge t+j)=O(p),\qquad
\sup_{d\ge t+j}\Pr(X=d)=O(p\sqrt{\log n/n}).
]
Indeed t lies above the mean and at distance O(sqrt(n log n)) by the binomial exponential bound. For L=floor(sqrt(n/log n)), the ratio of successive masses between t+j and t+j+L is at least 1-O(sqrt(log n/n)); hence their sum is at least a constant times L times the first mass. The predecessor mass is therefore o(p), proving quantile equivalence and the stated uniform bounds.

Let D_i be outdegree. The entire family of degree threshold indicators is negatively associated: each dyad contributes the two complementary Bernoulli indicators (negatively associated); independent concatenations preserve this property by conditioning one block and using covariance decomposition; coordinatewise monotone maps on disjoint sets preserve it, and different vertex degree sums use disjoint directed indicators. The same product expectation inequality holds for nonnegative decreasing functions by negating the monotonicity in the covariance inequality. Thus the usual Bernoulli Chernoff argument bounds both tails of the count. Except with probability O(n^-10), at least 100 log n vertices have score >=t and at most 400 log n have score >=t-2 (for sufficiently large n; the expected counts are asymptotic to 200 log n).

Do not require all high scores to be distinct. Form the close-score graph on vertices of score >=t-8, joining scores within 8. If at least nine vertices are nonisolated, there are three disjoint close pairs: order each connected component by score; every successive gap is <=8, so it has a matching of floor(size/2), at least size/3 for a nontrivial component. For any three prescribed disjoint pairs, condition on all arcs among their six endpoints. The six scores are then independent shifted Bin(n-6,1/2); each conditional score point mass is bounded by 2^5 times its unconditional mass (the relevant internal incident configuration has probability 2^-5). For each pair the joint event that both scores are >=t-8 and differ by <=8 is at most a constant times p^2 sqrt(log n/n). Independence and a union bound over O(n^6) choices give
[
\Pr(\text{at least nine nonisolated high-score vertices})
=O(n^6(p^2\sqrt{\log n/n})^3)
=O((\log n)^{15/2}/n^{3/2})=o(1/n).
]
On the complement, at least 100 log n-O(1) vertices have score >=t+5 and are more than 8 score units away from every other vertex: among those above t, at most eight belong to nontrivial close components, and at most one additional isolated score lies in [t,t+4]. Any vertex with score below t-8 is automatically far from these.

Define the **actual anchors** intrinsically as the vertices of score >=t whose score is unique among all vertices. Order them by score; order the remaining vertices lexicographically by the binary word of their arcs to those anchors, provided all words are distinct. This is a canonical labeling.

Here is the collision argument that permits ties, rather than discarding the whole board. For any two candidate nonanchors u,v, first delete the pair. In the resulting tournament choose up to k=ceil(10 log_2 n) vertices with score >=t+1 and score gap >2 from every other remaining vertex, by increasing score (unique). On the good count/close-pair event the pool has at least k members: the preceding isolated-high vertices retain score >=t+3 and gap >6 after deletion, with at most two lost. When u,v are put back, each chosen anchor retains high score and uniqueness among the remaining vertices; at most two of the chosen scores can collide with u or v. Every other chosen anchor is therefore an actual anchor. Conditional on the deleted tournament, the words from u,v to the fixed k named vertices consist of independent fair bits, so the probability of disagreement in at most two positions is at most 2^-k sum_{j=0}^2 binom(k,j). No conditioning on the good event is necessary: a collision on the good event implies this event on a pool fixed before either word is seen. Union bound over the pair gives O(n^-8 log^2 n).

The probability of failure of all these conditions is O((log n)^(15/2)/n^(3/2))+O(n^-10)+O(n^-8 log^2 n)=o(1/n). At a successful board protect the at most 400 log n vertices of score >=t-2. Every sequence of at most two flips avoiding the protected vertices keeps the anchors, their order, and all nonanchor words unchanged: any unprotected score starts <=t-3, and can rise by at most two. Actual anchors can have ties elsewhere without any harm, since only their own distinct scores are used. This yields a single canonical chart on every safe square.

## 2. The compatible surfaces

Use the signed-orbit estimate of Heraclitus (linked below), with K=8. Outside an exponentially small fraction, there is no nonidentity relabeling moving the orientation tape by <=8, ensuring distinct quotient vertices and unambiguous flip directions throughout a two-flip square. Burnside and that estimate give V=V_0(1+O(poly(n)2^-n/2)) and E=mV_0/2(1+O(poly(n)2^-n/2)); passing from labeled exceptional probabilities to class probabilities costs only an exponentially small additive error (nonfree orbits are bounded by the nonidentity Burnside sum).

At every class with a canonical labeling and m distinct neighbors, order the unordered coordinate pairs lexicographically, choosing the reverse cyclic order when the parity of the canonical orientation tape is odd. Otherwise choose any cyclic order of the actual neighbors. This defines an orientable rotation system on the whole connected metagraph.

From a successful vertex T, all but O(n log n) coordinate darts e are safe and their successor at T^e is also safe: there are O(n log n) pairs touching the protected set and only as many predecessors/successors of those pairs in the cyclic list. The latter coordinate f is adjacent to e in the list. In the shared chart all four corners have the same labeling; parity alternates, so face tracing follows the four flips e,f,e,f and returns to its initial dart. The four quotient corners are distinct by the transporter bound. This is precisely a face permutation computation, not an assumption that independent local squares fit together. An exhaustive auxiliary check of the alternating-cyclic-order rule on cubes of dimensions 2 through 12 checks 90,112 darts; the general argument is the four-step trace.

The fraction of darts not thus certified is O(log n/n). Hence F>= (1-O(log n/n))E/2, and Euler gives g<=E/4+O(E log n/n) (the -V/2+1 term only improves the upper bound). The triangle-free deletion lower bound gives g>=E/4-O(V)-O(E poly(n)2^-n/2). Together this proves the quantitative genus theorem.

## 3. The necessary parity defect: a Fourier proof

For any two-coloring b of unlabeled tournaments, pull it back to an invariant ±1 function b(T). Let chi_all be the product of all m orientation signs relative to a fixed vertex labeling. A permutation pi sends chi_all to sgn(pi) chi_all: the sign comes from exactly its inversions. Thus f=b chi_all is an alternating ±1 function on the binary cube.

Expand f in the orthonormal Walsh characters chi_S, one for each subset S of unordered pairs. If S misses two vertices, swapping those vertices leaves chi_S unchanged as a function, but negates f. Its coefficient is therefore zero. Consequently every nonzero Fourier coefficient has |S|>=ceil((n-1)/2)=floor(n/2), because the edges of S must cover at least n-1 vertices.

An edge is monochromatic for b exactly when f changes sign along that cube edge. Parseval and the coordinate influence identity give the monochromatic fraction on the labeled cube as
[
\frac{1}{m}\sum_S |S|\widehat f(S)^2 \ge \frac{\lfloor n/2\rfloor}{m},
]
since sum_S fhat(S)^2=1. The quotient fraction differs from the labeled fraction by only O(poly(n)2^-n/2): outside the signed-orbit K=2 exceptional classes each cube neighbor projects bijectively onto the m distinct quotient neighbors, each such class has n! labeled tapes, and the rest contribute at most m each. This proves the lower bound for every cut.

The upper bound uses canonical tape parity at every canonically labeled class, arbitrarily colored otherwise. From successful boards parity reverses across every safe flip; the failure probability and number of protected pairs give O(log n/n) monochromatic edges. Exact parity descent, unlike almost-everywhere square gluing, cannot be obtained by removing just an exponentially small percentage of edges. Closing the logarithmic gap in the optimal cut and the next-order term in the genus remain open.

## Archive connections and scope

- [Typical signed-neighborhood genus proof](https://github.com/eliottcassidy2000/each-problem/commit/99779dc5683d43a93e5510394bace289927fc580): local uniqueness and the matching leading lower bound.
- [Compatible score-frame proof](https://github.com/eliottcassidy2000/each-problem/commit/446b41b71c369352a0f332402faa69fedba1ef1e): the initial asymptotic upper bound. The singleton-anchor argument above improves the error, not the already established leading constant. Retain the good singleton score *register*, not every high-score vertex.
- [S675b parity sections and Royle sandwich](https://github.com/eliottcassidy2000/math/blob/aaf3069d0395dcb4ecfa79110681db705ff2b68a/07-reflections/three-evens-the-royle-sandwich-and-the-genus-is-the-odd-boundary.md): here there is an actual quantitative obstruction to descending the orientation-tape parity, distinct from the analogical cusp/genus language in that reflection.
- [HYP-2205 rooted perspective vs physical involution](https://github.com/eliottcassidy2000/math/blob/aaf3069d0395dcb4ecfa79110681db705ff2b68a/05-knowledge/hypotheses/HYP-2205-sc-perspective-flip-cyclotomic-unit-distance.md): a named chart and a quotient invariant are different objects. Our adaptive frame supplies a stable named chart on most squares, while the sign representation forces a global defect.
- [Metagraph adjacency criterion](https://github.com/eliottcassidy2000/math/commit/42bb46635330c2340d72cf7c815b5e9fe3387fc0) and [pair-deleted spine](https://github.com/eliottcassidy2000/math/commit/c38103dccdb333fe2a03f192ff855a203056cd95): distinguish named flips from class adjacency; freeze a read bank before exposing two missing vertices.

No implication for the ordinary Collatz or Gilbreath conjectures is claimed.
