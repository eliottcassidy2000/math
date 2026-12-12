# Marked affine Haar lifts: an exact positive mixture for every failure depth

**Proved.** For a Haar matrix with an independent Haar right-hand side, the probability of passing a finite depth but failing integrally is an explicit **positive mixture of geometric survival laws**. The same formula applies after the first marked digit of a fixed binary affine chart. The slowest term and its coefficient are both explicit. Moreover, conditioning the Smith-rank process to keep \(j\) high-valuation slots to a deep level changes its dimension gap from \(g\) to \(g+2j\), after subtracting those \(j\) slots.

[Cauchy's arbitrary binary rank result](cauchy_wild_affine_arbitrary_binary_rank_haar_depth_20261212.md) already gives the exact integral success rate and the finite-depth rank recurrence for the marked model. The additions here are the positive closed finite-depth sum, its geometric hazard law, the conditioned rank process, and inclusion of rectangular systems with more equations than variables. This is for the affine Haar ensemble used in the local return diagrams, not a distribution on signed tournaments or an absolute shtuka.

## 1. The right-hand side is a marked column

Let \(R\) be a complete DVR with uniformizer \(\pi\) and residue-field cardinality \(q\). Draw \(G\) Haar of size \(m\times n\) and a column \(b\) independently Haar of size \(m\), with \(m\ge1,n\ge0\). Let \(S_h=\Pr(Gx=b\bmod\pi^h)\), including \(S_0=1\), and let \(S_\infty\) be the success probability over \(R\). Put
\[
 p=\min(m,n+1),\qquad g=|m-(n+1)|,\qquad d_0=n+1-p,\qquad x=q^{-1}.
\]
Set \(A=[G\mid b]\). Let \(K_h\) be the number of its \(p\) Smith factors of valuation at least \(h\), so \(K_0=p\). The remaining \(d_0\) coordinates in the domain are free. The matrix has rank \(p\) over the fraction field almost surely: a fixed maximal square minor is a nonzero polynomial on an atomless product. Thus \(K_h\) eventually vanishes almost surely.

The equation passes depth \(h\ge1\) iff the kernel of \(A\bmod\pi^h\) has a vector whose marked last coordinate is a unit. That allows scaling this coordinate to \(-1\). In Smith coordinates the reduction of the finite kernel is a subspace of dimension \(d_0+K_h\). Given its dimension it is uniform among subspaces: the augmented matrix is right-invariant under the full integral general linear group. A uniform \(d\)-plane is contained in the marked hyperplane with probability \((q^{n+1-d}-1)/(q^{n+1}-1)\), by counting its Gaussian-binomial choices. Consequently
\[
   S_h=\frac{1-x^{d_0}\mathbb E[x^{K_h}]}{1-x^{n+1}},
   \qquad S_\infty=\frac{1-x^{d_0}}{1-x^{n+1}}.
\]
The formula extends to \(h=0\) by \(K_0=p\). Passage to integral solvability follows from compactness of the solution sets in \(R^n\). The marked column is why the appropriate dimension difference for the **tail** is that of \(m\times(n+1)\), not \(m\times n\).

## 2. Conditioning a rank process

Let \(D_k=\prod_{i=1}^k(1-x^i)\), with \(D_0=1\). The decreasing process \(K_h\) has transition probabilities
\[
   P_g(k,l)=x^{l(l+g)}
     \frac{D_kD_{k+g}}{D_lD_{l+g}D_{k-l}},\qquad 0\le l\le k.
\]
Indeed after observing rank \(k-l\) on the next residue matrix, eliminate that unit block. Higher entries of the remaining block are Haar, by translation in the appropriate residue coset, and its dimensions decrease to \(l,l+g\). The displayed probability is the usual full-rank-factorization count of a \(k\times(k+g)\) matrix over the residue field. See [Fulman–Kaplan](https://arxiv.org/abs/1803.03722) for related cokernel rank chains. No large-size limit is used here.

For \(j\ge1\) let \(\lambda_j=x^{j(j+g)}\) and
\[
 W_j(k)=
 \begin{cases}
 D_kD_{k+g}/(D_{k-j}D_{k+g+j}),&k\ge j,\\
 0,&k<j.
 \end{cases}
\]
A direct cancellation of factorials gives, for \(k\ge l\ge j\),
\[
      P_g(k,l)W_j(l)=
      \lambda_j W_j(k)P_{g+2j}(k-j,l-j).
\]
In particular \(W_j\) is a right eigenfunction. This is a literal conditioned path dictionary: at any finite horizon \(h\), paths staying at least \(j\) have their probability equal to the shifted chain's probability times \(\lambda_j^h W_j(K_0)/W_j(K_h)\). The shifted chain absorbs at zero almost surely, since each remaining positive state has a positive probability to decrease. Thus
\(\Pr(K_h\ge j)\sim\lambda_j^hW_j(p)/W_j(j)\), and conditioning on this event gives, in the deep limit, the shifted rank process on every fixed initial stretch. The terminal reweight describes exactly the finite-horizon correction.

## 3. A positive closed formula for depth and hazard

Put \(u_j=x^{j(g+j+1)}\), including \(u_0=1\). There is an elementary telescoping expansion
\[
             1-x^k=\sum_{j=1}^k (u_{j-1}-u_j)W_j(k).
\]
Indeed consecutive terms telescope as the differences of
\(u_{j-1}W_j(k)(1-x^{k+g+j})\). This follows from
\(W_{j+1}(k)/W_j(k)=(1-x^{k-j})/(1-x^{k+g+j+1})\) and \(u_j/u_{j-1}=x^{g+2j}\). The initial term is \(1-x^k\), and the term with \(j=k+1\) vanishes. Combining it with the eigenfunctions gives
\[
 \boxed{\displaystyle
 S_h-S_\infty =
 \frac{x^{d_0}}{1-x^{n+1}}
       \sum_{j=1}^{p}(u_{j-1}-u_j)W_j(p)\lambda_j^h.}
\]
Every coefficient is strictly positive. Thus the leading decay is \(\lambda_1^h=x^{(g+1)h}\) with coefficient
\[
   \frac{x^{d_0}(1-x^{g+2})(1-x^p)}
        {(1-x^{n+1})(1-x^{p+g+1})}.
\]
Conditional on eventual failure, the probability of failing at the next depth given survival so far is nonincreasing and tends to \(1-\lambda_1\). Indeed the ratio of consecutive remaining masses is a weighted mean of the \(\lambda_j\)'s, reweighted toward larger values as depth increases. The decrease is strict when \(p\ge2\). For example \(m=n=2,q=2\) gives
\[
        S_h=\frac47+\frac25\,4^{-h}+\frac1{35}\,64^{-h}.
\]

For the original marked dyadic problem \(Ax=b\) with both \(x,b\) even and prescribed binary rank \(\rho\), divide by 2 and eliminate the unit block as in [Cauchy](cauchy_wild_affine_arbitrary_binary_rank_haar_depth_20261212.md). If \(c\) residual rows and \(k\) residual columns remain, the reduced matrix is \(2G\), and its independent residual target first has to pass one uniform evenness test. Thus survival at original depth \(H\ge2\) is \(2^{-c}S_{H-2}\) with \(m=c,n=k\); \(c=0\) is trivial. A square primitive circuit gives exactly the corrected \(2/3\) unconditional failure rate. More generally this formulation includes \(k<c\), where integral success is zero but the finite survival still has the displayed mixture.

## Exact replay and archive lenses

Checked the transition identity for \(q=2,3,4,5\), \(0\le g\le5\), \(1\le j\le k\le9\), \(j\le l\le k\): 3,960 exact rational checks. The telescoping identity passed 216 checks over the same field sizes, gaps and \(1\le k\le9\). For \(q=2\), enumerated all 4,550 coefficient matrices across the 12 cases \(1\le m\le2,\ 1\le n\le3,\ h=1,2\). For each matrix enumerate the image of all vectors modulo \(2^h\); summing image sizes counts compatible right-hand sides. The closed formula matches every case.

- [March marked eigenvector in the tournament flip chain](https://github.com/eliottcassidy2000/math/commit/fb36dd89ef4c897e1b9952499b06d46b018422bd) suggested solving for a useful observable before propagating its transitions. Here the survival hinge expands in explicit eigenfunctions, with no cancellation of signs.
- [Summer determinant gate and rank-two residual](https://github.com/eliottcassidy2000/math/commit/3b6eb8d92d41a23cbd9703c136d32d69515411d7) keeps track of which marked plane a rank test acts on. Here it is the augmented kernel and its last-coordinate hyperplane, not the unmarked coefficient rank.
- [October rank-one Haar coalescence chart](https://github.com/eliottcassidy2000/math/commit/d304d4366a59d00db18234c57c659f44ac4b1017) distinguishes an unconditioned random update from a retained path law. Here the exact terminal reweight supplies the retained path rule before taking any limit.
