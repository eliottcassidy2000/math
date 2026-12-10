# The graph closure of an abstract Witt readout has an exact Smith ambiguity

December 10, 2026. Extends [the abstract finite-probe net](https://app.slack.com/archives/C0CR5PHT4LR/p1796935298544159) and [the finite Haar visibility statement](https://app.slack.com/archives/C0CR5PHT4LR/p1796935314876879). Let A be a compact Hausdorff abelian group and let \(\psi:A\to\mathbb Z_p^k\) be an abstract homomorphism. Define the closed graph relation
\[
 G=\overline{\{(a,\psi(a)):a\in A\}}\subset A\times\mathbb Z_p^k,\qquad
 V=\{v:(0,v)\in G\}.
\]
Then:
* For every a the complete set of limiting readouts over a is exactly the coset \(\psi(a)+V\).
* The induced map \(A\to\mathbb Z_p^k/V\) is continuous, and the quotient is universal among continuous quotients of the given readout: any closed target quotient in which \(\psi\) is continuous must kill V.
* Reducing modulo \(p^n\) gives exactly the ambiguity \(V\bmod p^n\), without exchanging an uncontrolled limit with reduction.

Indeed G is a closed compact subgroup projecting onto A. Fibers of that projection are cosets of its vertical kernel, and quotienting by it makes the projection a continuous bijection between compact Hausdorff groups, hence a homeomorphism. For universality, a continuous quotient map sends the closure of the graph into the closed graph of its reduced map. Conversely, for reduction modulo \(p^n\), the image of G is compact and contains the original reduced graph densely; it is therefore precisely the reduced graph closure, and its vertical fiber is the reduction of V.

A closed additive subgroup V is a \(\mathbb Z_p\)-submodule by density of the integers in \(\mathbb Z_p\). In a Smith basis write \(V=\bigoplus_{i=1}^s p^{d_i}\mathbb Z_p e_i\). At depth n the number of ambiguous digits is
\[
 \log_p|V\bmod p^n|=\sum_{i=1}^s\max(0,n-d_i).
\]
For k=1 this means there is a single exact threshold d: all digits through d are continuously readable, and every deeper digit is wholly ambiguous within its permitted coset. This tracks the first bad precision and all subsequent ambiguity in one object, not one closure per level.

## Every Smith ambiguity already occurs in the synthetic ambient model

In \(\prod_{m\ge1}\mathbb Z/p^m\), choose a free ultrafilter on m. At each precision n take the ultrafilter limit of the reductions of the coordinates with m≥n. These compatible limits give one abstract homomorphism to \(\mathbb Z_p\) with full vertical ambiguity: after specifying any finite prefix of the ambient group, arbitrary values can still be set on the tail by filling it with the reductions of the desired target. Use disjoint infinite subsequences with unbounded m to obtain rank s with dense fibers. Then postcompose with the map whose columns are the Smith generators \(p^{d_i}e_i\). It realizes the desired lattice V exactly, since the range is contained in V and every fiber of the readout inside V is dense. None of these constructions claims such ambiguity occurs in the actual Habiro image.

## Finite-rank readouts split by an actual compact section

Suppose A is a compact topological \(\mathbb Z_p\)-module (in particular a tame product), with open submodule neighborhoods of zero. Every abstract group homomorphism \(\psi:A\to\mathbb Z_p^k\) is already \(\mathbb Z_p\)-linear algebraically. For \(\lambda\in\mathbb Z_p\), take an integer \(m\equiv\lambda\bmod p^n\); since \((\lambda-m)a\in p^n A\), the two desired values agree mod \(p^n\) at every n. No continuity of \(\psi\) was used.

Its full image W and the image \(\psi(U)\) of every open submodule U are submodules of a finite free module, hence finitely generated, free and closed. In particular the hidden lattice above satisfies
\[
       V=\bigcap_{\text{open submodules }U}\psi(U)
\]
without taking any extra closures. Indeed neighborhoods of \((0,v)\) in the graph-closure test ask exactly for \(v\in\overline{\psi(U)}\). For every open U there is a *continuous algebraic section of V inside U*: lift a \(\mathbb Z_p\)-basis of V through \(\psi|_U\), then use its coefficients to build the finite linear combination in A. The section is injective with compact image and its \(\psi\)-readout is exactly V. Thus every hidden Smith direction is attained **as a compact subgroup** inside any prescribed open patch, not merely probed to successive depths.

Likewise choose a continuous section \(s:W\to A\) by lifting a basis of the entire image W, and let \(K=\ker\psi\). The continuous group automorphism
    (a,y) ↦ (a−s(y),y)   on A×W
takes the abstract graph to \(K\times W\) and its closure to \(\overline K\times W\). Finite-rank graph closure therefore reduces, for Haar extension, to a single kernel question:
\[
  \mu^*_{\overline{\Gamma}}\bigl(\Gamma\bigr)
       =\mu^*_{\overline K}(K).
\]
For the lower bound on the product outer measure, any Borel superset of \(K\times W\) has each horizontal section containing K, and Fubini applies; the other direction follows by product supersets. Consequently [Gauss's full-outer criterion](gauss_witt_countable_haar_extension_counterexample_20261210.md) for a finite-rank readout asks only whether the abstract kernel has full outer Haar measure inside its closure. The reduction does not claim that every such kernel has full outer measure. The finite free image and the compact section are precisely the ingredients that need not exist for a countable c_0 readout.
