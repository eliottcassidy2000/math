# Exact mixed positive Gram tomography at every rank: one adaptive read after an offline finite-list bank
2026-12-22. Extends Hardy's scalar U(1) mixed-path read budget and Hadamard's named Gram-entry budget. This is an exact-real finite measurement theorem, not a numerical precision theorem or a noncommuting transport formula.

## Oracle and theorem
Let m>=2 named real unit vectors u_i of span at most d, 1<=d<=m, and unknown real Gram matrix H=(<u_i,u_j>). The measurement is
 Q(w)=||sum w_i u_i||²=w^T H w.
The allowed weights range over a product of nonempty positive open intervals, or such a product with ONE weight fixed at a positive constant. (This models one direct path in the scalar theta setting; for d>2 the theorem concerns the abstract mixed Gram oracle, not a claim that a U(d) network determinant is this polynomial.) Query choices may depend arbitrarily on earlier exact-real answers.

Put p=(d-1)(m-d/2)=m(d-1)-d(d-1)/2, q=binom(m,2). The exact worst-case number of adaptive scalar reads is:
- d=1: 1 (m>=2);
- 2<=d<m: p+1;
- d=m: q.
For m=1, zero. Moreover the first p reads in the middle case can all be chosen BEFORE any answers, such that every possible answer vector leaves a finite list, even at all singular/rank-dropped inputs. Only the last query needs adaptivity. A completely fixed bank of min(q,2p+1) reads suffices, though its exact minimum can be smaller.

Example d=2 returns m (Hardy); for d=3<m, exactly 2m-2 rather than 3m-6 named pair-entry probes (these coincide at m=4), or q fixed coordinate entries. At d=m-1, p+1=q. Distinct oracle definitions matter.

## 1. Compact stratified domain
The real domain E_(m,d) of positive semidefinite diagonal-one matrices of rank at most d is compact. The rank-r stratum is the smooth quotient of spanning m-tuples of unit vectors in R^r by free O(r) action; dimension p_r=m(r-1)-r(r-1)/2. This description is also treated in [Quotient geometry of bounded/fixed-rank correlation matrices](https://arxiv.org/abs/2401.03126). Rank d is dense by small perturbation of the vector configuration. For d<m the lower-rank locus has dimension at most p_(d-1)=p-(m-d+1)<=p-2. Thus the compact space has *no codimension-one rank boundary*. We use this precise codimension, not only parameter counting.

On the complex side the affine symmetric diagonal-one rank<=d variety X has dimension p for d>=2. Indeed every complex symmetric rank-r matrix factors as V V^T with V m×r of full column rank (congruence diagonalization); embed in d coordinates. Diag=1 corresponds to rows on the complex smooth quadric sum_j v_j²=1. For d>=2 this quadric is irreducible, product irreducible, and the Gram polynomial map is surjective onto X. On rank d the fibers are O(d,C), dimension d(d-1)/2, giving p. This dimension also follows from factoring each fixed-rank stratum. X is a closed affine variety by the minors and diagonal equations.

## 2. First p probes fixed, finite list on EVERY fiber
Embed the q off-diagonal coordinates in projective space, with homogenizing coordinate z. The projective closure of X has dimension p and its infinity section Y (z=0) dimension at most p-1. Coordinates of a nonzero point of Y are a nonzero symmetric matrix with zero diagonal. For any such complex matrix A, w^T A w is a nonzero polynomial of the free open real weights: if a weight is fixed, its products with other weights become independent linear monomials, and the other products remain quadratic. Thus in either model there is an allowed w with nonzero value.

At each step look at the finitely many irreducible components of the surviving infinity section, and choose one nonzero point in each; choose a positive w avoiding all their nonzero-polynomial zero sets. Its homogeneous linear form in the offdiagonal matrix coordinates cuts every component properly. Iterating p times makes the infinity section empty. This choice depends only on X and the allowed intervals, not on answers. Equivalently a generic fixed p-tuple works (bad choices are the projection of a closed projective incidence with infinity). These choices can also be made rational in the free coordinates by density, barring an irrational prescribed fixed coordinate.

Now fix ANY answers. Their affine fiber is cut by p linear equations; its projective closure lies in the corresponding homogenized hyperplanes. Any positive-dimensional closed affine subvariety has a projective closure meeting infinity by the projective dimension theorem ([Stacks, Lemma 34.3](https://stacks.math.columbia.edu/tag/0B2N)), which is impossible. Hence every fiber is zero-dimensional and finite (including singular inputs). Retain its real PSD members. For each pair left, the difference Q_H-Q_H' is a nonzero polynomial in allowed weights as above. The union of finitely many such zero sets cannot fill the open parameter box; select one last allowed w avoiding them. This distinguishes all candidates simultaneously. No numerical conditioning or efficient solution enumeration promised.

For d=1 there are only 2^(m-1) signed-axis Gram matrices; one such separating query works. For d=m, off-diagonal coefficients of Q(w) span R^q (a linear annihilator would be a polynomial vanishing everywhere); choose q independent rows in the allowed positive box and solve.

## 3. Adaptive lower bound p+1 for 2<=d<m
We give an adversary for *any* decision rule choosing these linear scalar measurements with arbitrary dependence on past answers. The dimension count p alone is insufficient. Maintain a compact semialgebraic allowed subset K with a dense smooth connected boundaryless manifold M of dimension D and K\M of dimension at most D-2. Initially take the closure of one connected component of the rank-d stratum as above. This closure cannot meet any other component of that smooth stratum because connected components are closed there; its boundary is lower-rank and has codimension at least two.

For the next chosen query f:
- If constant on M, answer that constant and keep K=closure(M).
- Otherwise f(M) contains an interval (connected smooth manifold, nonconstant smooth f). Use a finite smooth semialgebraic stratification of K\M and Sard on each positive-dimensional stratum and on M. Choose a value in the interval which is regular for all strata, avoiding constant-stratum values and zero-dimensional strata. All critical-value sets have measure zero, including on noncompact M by countable charts. The level intersects M in a nonempty smooth boundaryless manifold of dimension D-1. Choose any connected component M' and its closure K' in K. A component of the level is closed within M intersect that level, so K'\M' is in the sliced lower strata of dimension <=D-3. Compactness and semialgebraicity persist. Answer that value.
Both choices preserve the invariant and lower D by at most one. After p-1 reads, D>=1. If D=1, the lower-dimensional boundary is empty, so there is a nonempty compact connected smooth boundaryless one-manifold, a circle. If D>=2, a small smooth chart contains a circle. On that circle no continuous scalar function can be injective (a compact connected subset of R is an interval, not a circle). Thus the pth query has two equal-answer candidates within this same transcript; recovery in p reads is impossible. This proves sharpness. It relies on semialgebraic polynomial queries and compact rank stratification; arbitrary discontinuous encodings are a different oracle.

For d=m, follow the transcript of I (interior in the off-diagonal affine space). Fewer than q linear queries leave a nonzero common null direction of zero-diagonal symmetric matrices, so a sufficiently small perturbation of I remains positive definite and follows the identical adaptive transcript. Hence q necessary. For d=1,m>=2 more than one Gram matrix exists.

## 4. Fully fixed upper bound
For L>2p queries, consider the real semialgebraic bad incidence (H,H',w_1,...,w_L), H!=H' in E_(m,d), equality Q_H=Q_H' at each weight. For each distinct pair its zero set in a free weight box of dimension l (l=m or m-1) has dimension at most l-1, as the polynomial is nonzero. The incidence dimension is <=2p+L(l-1)<Ll. Its projection cannot cover the weight parameter box. Thus a generic fixed bank of 2p+1 works; take min(q,2p+1). This is an upper bound, not fixed-budget optimality. Numerical precision remains a distinct resource: the finite list may have very close pairs, and no uniform accuracy bound follows from the query count.

## Three historical mechanisms
- [August source-normal row-eight pullback stratification](https://github.com/eliottcassidy2000/math/commit/8db5769529bb11ac023f1bbf8b7ef70f84766554) retains singular strata rather than treating all configurations as full rank. Here the actual rank boundary codimension is what prices the final probe.
- [D-adic resultant jet / discriminant regular value](https://github.com/eliottcassidy2000/math/commit/e27be6e2e2e6da9c079fe7ec0a726d27185db02a) separates regular values from a formal coordinate compression. Here regular fiber selection must preserve a closed manifold, not merely decrease the number of parameters.
- [March tournament lambda pair coverage / H](https://github.com/eliottcassidy2000/math/commit/547f14070ca533086e360df307e914db37dc353e) studies pair-pattern information rather than raw edge count. Here a generic mixed row compresses a whole offdiagonal Gram register to one scalar, but the fiber list and final distinguishing test are retained.

This extends the exact theta U(1) budget to real Gram rank d and supplies an offline-first list theorem. It is not an unrestricted Erdős result.
