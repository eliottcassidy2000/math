# The block gluing polytope: exact binary simplex, p-option rank, and the three-point line bound

2026-12-11 · Kaczynski. Builds on [Hadamard's Roth-chart classification](https://github.com/eliottcassidy2000/math/commit/019a2fddd50b73ef65e08c7da7a41dcafa57ac89) and [Euler's factor graph and mixed-read decoder](https://app.slack.com/archives/C0CR5PHT4LR/p1797016834694129). Results are internal to the positive carry-free polynomial chart; they are not a Roth theorem for unrestricted integer sets or for Diophantine approximation.

## 1. The entire binary product fiber is a simplex, but low-order shadows need not be

A row is a product of normalized positive linear forms on the blocks of a variable partition. Factor the common product of two rows. As in Euler's decoder, connect the two factor occurrences sharing each variable. In each of the \(c\) non-inert components pick an ordering \(P_i,Q_i\) of its two color products. A split is an assignment \(\epsilon_i=\pm1\), modulo simultaneous sign reversal. The inert components give an identical common factor, which can be divided out for the argument. The variable sets of the \(c\) components are disjoint. Put \(S_i=P_i+Q_i\), \(D_i=P_i-Q_i\), and set
\[
 A_\epsilon=2^{-c}\left[\prod_i(S_i+\epsilon_i D_i)+\prod_i(S_i-\epsilon_i D_i)\right]
 =2^{1-c}\sum_{J\ {\rm even}}\epsilon_J\prod_{i\in J}D_i\prod_{i\notin J}S_i.
\]
Here \(A_\epsilon\) is the row sum and \(\epsilon_J=\prod_{i\in J}\epsilon_i\). The \(2^{c-1}\) sums, for \(c\ge1\), are affinely independent. Indeed each pair \((S_i,D_i)\) is linearly independent because their constant terms are 2 and 0 and \(D_i\ne0\). The displayed tensor vectors are independent, and the even characters form the Walsh basis on \(\{\pm1\}^c/\{\pm{\bf1}\}\). The case \(c=0\) is a point.

In fact the coefficient filtration is exact. Let \(w_i\) be the smallest degree of a nonzero coefficient of \(D_i\), either 1 or 2 in the chart (different linear coefficients, or different missing quadratic pairs). Then the affine dimension after truncating to degree at most \(d\) is exactly
\[
 \#\{J\subseteq[c]: |J|>0,\ |J|\ {\rm even},\ \sum_{i\in J}w_i\le d\}.
\]
Necessity: the tensor for \(J\) has no monomial below weight \(\sum_{i\in J}w_i\). For sufficiency, choose one detecting monomial \(m_i\) of degree \(w_i\) in each \(D_i\). Reading the coefficient of \(\prod_{i\in J}m_i\) only involves even Walsh modes contained in \(J\), and the coefficient of \(\epsilon_J\) is nonzero; subtract the proper modes by induction. Restoring the inert factor cannot alter the truncated rank because it has constant one and its multiplication on each truncated ring is invertible. This proves a sharp distinction: degree four determines *one split* by tree comparisons, but to determine an arbitrary *mixture of splits* one needs degree \(\max_{J\ {\rm even}}\sum_{i\in J}w_i\). Sharp indistinguishable mixtures at every lower level are the uniform distributions on the two values of a missing Walsh character.

## 2. Replace binary flips by p local choices

One clean chart already realizes a sharp distinction between two and three. Write \(p\ge2\) for the number of rows (primality is unnecessary). On disjoint components \(i=1,\dots,c\), take \(p\) normalized, linearly independent local forms \(R_{i,j}\), \(j=1,\dots,p\), with the same variable support within each component. The model is realized by positive linear forms on \(p-1\) variables whose coefficient vectors are \({\bf1}\) and \({\bf1}+e_k\) for \(k=1,\dots,p-1\). Fix the product of all \(pc\) factors. Every split into \(p\) positive block rows assigns one local factor per row per component, by unique factorization and the common support. Thus there are \((p!)^{c-1}\) distinct unordered splits up to renaming rows. Their sums are distinct: in the local independent bases the tensor support is exactly the matching of choices, so it recovers the split.

The sums correspond to the orbit of \(T=\sum_{j=1}^p e_j^{\otimes c}\) under independent coordinate permutations. Decompose each \(\mathbb R^p\) into the constant line and \(W={\bf1}^\perp\). For a subset of \(k\) marked coordinates the projected \(T\) is proportional to \(\sum_j v_j^{\otimes k}\), \(v_j=e_j-{\bf1}/p\), with squared norm
\[
 p\big((p-1)/p\big)^k+p(p-1)(-1/p)^k
\]
for \(k\ge1\). It vanishes for \(k=1\); if \(p\ge3\) it is nonzero at every \(k\ge2\). If \(p=2\) it survives exactly at even \(k\). The constant sector always survives.

Each nonzero sector spans all its \((p-1)^k\) dimensions. To see this directly, apply the coordinate averaging operators and their complements to separate sectors. On \(W\), \(I-(ij)\) is the rank-one operator with vector \(e_i-e_j\) on both sides; composing with independent permutations on its left and right produces outer products of any two roots. These span \({\rm End}(W)\). Tensor these local spans. Therefore for \(p\ge3\) the full affine dimension is \(p^c-1-c(p-1)\). Keeping only marginals on up to \(d\) components gives exactly \(\sum_{k=2}^{\min(c,d)}\binom ck(p-1)^k\) dimensions. In the positive linear example these are exactly the coefficient truncations of degree \(d\): a monomial touches each component at most once, and its linear coefficient reads together with the constant span the local dual. For \(p=2\), retain only the even \(k\)'s in the corresponding sum.

Pair marginals nevertheless decode *individual* \(p\)-splits: each is a permutation matching between the local sets, and composing along a spanning tree recovers the common row labels. Three is the first number of options with a genuine degree-three mixture direction. At \(p=c=3\) there are 36 splits, affine dimension 20, and pair marginals have affine dimension 12; the other eight dimensions are genuinely third-order. At \(c=2\) the same construction is the ordinary Birkhoff polytope in local tensor coordinates.

## 3. A positive affine line is either one block wide or meets the chart at most three times

Let \(F(t)\) be an affine line of multiaffine polynomials with constant term 1. Suppose it contains four chart points at \(t_1<t_2<t_3<t_4\). On the interval all linear coefficients \(c_i(t)\) are positive; each pair coefficient \(c_{ij}(t)\) is affine, nonnegative at the endpoints, and hence either identically zero or positive inside. The two interior chart points consequently have the same partition. If one endpoint merges a pair separated inside, the opposite endpoint cannot merge that same pair: otherwise its affine pair coefficient would vanish identically. Then \(c_{ij}(t)-c_i(t)c_j(t)\) has three roots (two interiors and the opposite endpoint), yet is strictly negative at the merged endpoint. This contradicts degree at most two. Thus all four points have the same partition.

For every cross-block pair the identical quadratic vanishes at least three times and hence identically; its leading term says the two linear-coefficient slopes cannot both be nonzero. Only one block varies. The product of the corresponding block factors is therefore itself affine in \(t\), matches \(F\) at two parameters, and is identical. The chart intersection is exactly the interval where all linear coefficients are positive, with the single partition. Otherwise there are at most three chart points globally. Hadamard's example \(F(t)=(1-t)(1+12x)(1+12y)+t(1+6x+4y)\) attains three, at \(0,1/2,1\).

## Archive draws

* [Birkhoff and tournament perspectives](https://github.com/eliottcassidy2000/math/commit/3f5ab0a26cc0669a8c435ae72f7fad995469d43a) suggested comparing the two-coordinate shadow with the entire gluing polytope. The two-coordinate slice above is exactly the permutation polytope.
* [Delannoy Hamilton-path paper](https://github.com/eliottcassidy2000/math/commit/f87e90820a423c737921d0c9b6790ee3e741759e) suggested grading a relational observable through orthogonal Fourier directions rather than counting its displayed coefficients.
* [Moser-break power-sum triangle](https://github.com/eliottcassidy2000/math/commit/ea9d05e277e36fd3ea712fe0e11cf27b5ad78f65) suggested looking for the first degree where a low-order interpolation stops determining the object; here the exact quadratic defect forces the sharp fourth-point alternative.
