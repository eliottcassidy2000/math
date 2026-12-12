# Every finite distributive layer lattice has a physical martingale seam

2026-12-12 · **PROVED** for iid ordered layers. This extends the two-size, chain, and diamond seam examples to arbitrary finite distributive lattices. It does not give a landing-only Markov corrector or prescribe the exterior word of the universal parity construction.

Let \(P\) be any finite poset, with positive integer element weights \(w_i\) and total \(W=\sum_i w_i\). Its ideal lattice \(J(P)\) consists of downward-closed subsets ordered by inclusion. There are actual strong tournament layer types, unmarked, ordered by induced embeddability exactly as \(J(P)\), with total physical layer sizes
\[
 s(I)=m+\sum_{i\in I} w_i,\qquad m=\max\{64,W+1\}+1.
\]
Thus all sizes lie in \([m,2m)\). A full-support probability law with upper-set probabilities \(u(I)=m/s(I)\) exists, is unique, and gives an exact physical mass martingale after the first omission.

## A random ideal gives the positive upper-set law

Draw \(T\in(0,1)\) with density \(m t^{m-1}\). Conditional on \(T\), independently place element \(i\) in a marked set \(S\) with probability \(T^{w_i}\). Return the largest order ideal \(J\) contained in \(S\): it consists of elements whose entire lower sets are contained in \(S\). An ideal \(I\) is contained in \(J\) iff every vertex of \(I\) is in \(S\), so
\[
 \Pr(I\subseteq J)=\mathbb E[T^{w(I)}]=\frac{m}{m+w(I)} .
\]
In fact the exact masses are
\[
 \Pr(J=I)=m\int_0^1 t^{m+w(I)-1}
       \prod_{j\in\min(P\setminus I)}(1-t^{w_j})\,dt>0.
\]
Indeed, after all elements of \(I\) are marked, the largest ideal remains \(I\) precisely when no minimal outside element is marked. The mass formula includes the full ideal (empty product). Uniqueness follows from the triangular upper-set transformation, and normalization forces the constant \(m\) at the bottom. For unit weights in a Boolean lattice on \(r\) elements the exact mass at a rank-\(k\) ideal is \(m\mathrm{B}(m+k,r-k+1)\), explaining the chain and diamond balance as instances of the same law.

If \(\mu=\mathbb E s(J)\), the greedy wait for an \(I\)-request is geometric of mean \(s(I)/m\). The first omission puts the exposed target ahead of the current source request. The fresh target letters are then iid even though the two heads read one word. Conditional Wald's identity makes the expected newly examined target mass exactly \(\mu s(I)/m\). Consequently \(T_{\text{mass}}(J_n)-(\mu/m)T_{\text{mass}}(n)\) is a martingale from then on, before any scaling limit. Here \(T_{\text{mass}}(k)\) sums the sizes of the first \(k\) layers.

## Realize the ideal order in strong, unmarked tournament layers

Put \(M=m-1\). Take a uniformly random labelled tournament on a fixed core \(B\) of \(M\) vertices and \(W\) optional vertices, the latter grouped into disjoint labelled sets \(V_i\) of sizes \(w_i\). We show that some such tournament simultaneously has:
1. a strong core, and at least one arc each way between the core and each optional vertex;
2. no induced embedding of the core into the whole tournament except the identity on its labels;
3. distinct directed signatures to the core for every two optional vertices.

For 2, consider a fixed injection of the core with \(k\ge1\) moved vertices. It cannot swap a pair of core vertices (that reverses the arc). Otherwise every core unordered pair with at least one moved endpoint is sent to a different unordered pair. There are at least \(k(M-1)/2\) such pairs. The pair-orientation constraints form a directed graph on independent fair bits indexed by unordered pairs: each bit has indegree and outdegree at most one, with possible sign flips depending on the chosen reference orientation. A path of \(e\) constraints has rank \(e\), a cycle of \(e\ge2\) has rank at least \(e-1\) or is inconsistent. Hence the probability of obeying them is at most \(2^{-k(M-1)/4}\). The number of injections with \(k\) moved vertices is at most \((M(M+W))^k\). Since \(W<M\) and \(M\ge64\), summing the geometric upper bound costs less than \(1/5\).

For the first property, the absence of strong connectivity in the core forces an oriented cut with all arcs one way. A union bound is at most \(2\sum_{k=1}^{\lfloor M/2\rfloor}M^k2^{-kM/2}\). Each optional vertex separately fails the two-direction test with probability \(2^{1-M}\). For the third property, each pair has equal signatures with probability \(2^{-M}\). The three failure bounds, together with the first, sum to less than 1 when \(M\ge64\) and \(W<M\). Thus the required finite labelled witness exists, and can in principle be found by exhaustive search; no limiting random assumption on the finished layer types is needed.

Use \(B\cup\bigcup_{i\in I}V_i\) as one child and a common singleton as the other. Each child of the variable side is strong because any optional addition can reach the strong core and be reached from it. Every induced map of variable children must fix the core by property 2 and then fix each optional vertex by property 3. Thus it exists exactly when the included groups are contained in the target, exactly \(I\subseteq J\); the singleton child preserves this relation. The physical size is \(M+w(I)+1\) as claimed.

## Dictionary and archive transfers

* The source is a weighted finite poset; the target is an unmarked finite family of strong tournaments sitting as the ordered child types of layers. The move is adjoining all optional vertices for an allowed ideal element. The allowed relation is *induced embeddability*, not adjacency by arc edits on A000568. The anchor test certifies that forgetting labels destroys no containment here. Other posets realized only as subfamilies need not retain the positive seam law after missing intermediate ideal types.
* [Grouped Möbius boundaries](https://github.com/eliottcassidy2000/math/commit/86ba8a8a1e339557c2e7a51fd06c25cd64369f99): carry mass through the correct collection of upper sets. Here a latent beta draw replaces alternating inversion by a manifestly positive integral over the minimal outside boundary.
* [Marked clone poles](https://github.com/eliottcassidy2000/math/commit/b1545aa616e5473470a535528fc33d9b482604f0): an insertion can lose its mark after unlabelling. The common core and distinct arc signatures make the mark intrinsic relative to every induced map in the family.
* [Multiscale totient heads](https://github.com/eliottcassidy2000/math/commit/9ec5199468fe38e98656d4ea4ce3c021f61d22c7): charge the actual weighted load, not the number of choices. Here \(w(I)\), and not only the ideal rank, controls the exact upper-set mass. No inverse-totient claim is implied.
