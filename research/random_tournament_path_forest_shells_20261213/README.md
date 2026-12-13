# The path-forest fluctuation shells of a random tournament

Follow-up to [Hadamard's exact path Fourier expansion](https://github.com/eliottcassidy2000/math/blob/e027a2e812c4389131a2621418b3c72f584fd23a/research/random_tournament_hamilton_paths_triangle_fourier_expansion_20261213.md), [Euler's sharp triangle-predictor error](https://app.slack.com/archives/C0CR5PHT4LR/p1797125307853299), and [Littlewood's third-scale log law](https://github.com/eliottcassidy2000/math/blob/33075195c17e6dc2799f3b5c13f35d10e5d3959d/research/littlewood_random_hamilton_paths_third_scale_joint_law_20261213.md). The projection here is on *exact disjoint forest types*, not on powers of the single triangle count. This distinction removes the overlapping fork and star terms introduced by a triangle-count power; their absence here does not contradict the other error constants.

## Exact shells and a sharp error at every fixed depth

Let $R_n=H/(n!/2^{n-1})$ for a uniform labeled tournament. On each unordered pair choose an independent fair sign, read oppositely at the two endpoints. For a simple even-length undirected path $P$, let $e(P)$ be the product of its signs read along the path, unchanged by reversing it. If $F$ is a collection of vertex-disjoint even paths, define $e(F)=\prod_{P\in F}e(P)$. Distinct supports are orthogonal in mean square.

For a vector of nonnegative multiplicities $m=(m_1,m_2,\ldots)$, let $A_m$ sum $e(F)$ over forests with $m_r$ paths of length $2r$. Write $s=\sum_r2rm_r,\quad c=\sum_r m_r,\quad d=s-c=\sum_r(2r-1)m_r$, and $(n)_s=n(n-1)\cdots(n-s+1)$. Define shell $B_{d,n}=\sum_{m:s-c=d}2^c A_m/(n)_s$, with infeasible types omitted and $B_{0,n}=1$.

Expanding the product of one plus the signed arc along each permuted path gives $R_n=\sum_d B_{d,n}$: each admissible selected path is contracted to a block, leaving $(n-s)!$ permutations of the blocks and other vertices. Reversing any odd-length block cancels its coefficient; each even block doubles it. Assigning distinct vertices to the forest gives $(n)_{s+c}/(2^c\prod m_r!)$ supports, because directions and equal-length block order do not matter. Consequently the exact variance of a type's contribution is
$$
     \frac{(n)_{s+c}}{(n)_s^2}\frac{2^c}{\prod m_r!}.
$$
For each fixed $d>0$, set $v_d=[z^d]\exp(2z/(1-z^2))$. Indeed the sum of $2^c/\prod m_r!$ over types of grade $d$ factors into one exponential per eligible length. Termwise, $n^d$ times each exact variance tends to its corresponding coefficient. The first $v_d$ are $2,2,10/3,14/3,94/15,394/45$.

The higher-shell tail is uniform: for feasible types, $(n)_{s+c}/(n)_s^2\le n^c/(n)_s\le e^s n^{c-s}$. Since $s\le2d$, the $d$-shell variance is at most $e^{2d}n^{-d}v_d$. Nonnegativity gives $v_d\le 2^d\exp(4/3)$ by evaluating at $z=1/2$. Thus for fixed $D$ the sum of variances from $d\ge D+2$ is $O_D(n^{-D-2})$. In particular
$$
 \lim_{n\to\infty} n^{D+1}\mathbb E\bigl(R_n-\sum_{d=0}^D B_{d,n}\bigr)^2=v_{D+1}.
$$
The error after exact triangle and disjoint-wedge-pair shells has leading variance $10/3$, not the $76/3$ of the triangle-power approximation. Keeping the next shell drops mean-square error from order $n^{-3}$ to order $n^{-4}$, with constant $14/3$.

## The simultaneous limit, including the new independent coordinate

Let $Y_{r,n}=\sqrt2\,n^{-(2r+1)/2} A_{\mathbf e_r}$. For every fixed finite set of lengths these variables converge jointly, with all mixed moments, to independent standard Gaussians $Z_r$. More generally, for any finitely many types, the normalized forest reads
$$
      \frac{2^{c/2} A_m}{n^{(s+c)/2}}
      \quad\longrightarrow\quad
      \prod_r \frac{\mathrm{He}_{m_r}(Z_r)}{m_r!}
$$
jointly, where the probabilists' Hermite polynomial has generating function $\exp(zt-t^2/2)=\sum_k\mathrm{He}_k(z)t^k/k!$.

**Moment proof.** Expand the joint moments of the single-path reads. In a tuple of $k$ path factors with total traversed edge count $L$, an edge must be used at least twice for the sign expectation not to vanish. Every connected component of the union contains at least two factors, since an isolated path factor would use each of its edges only once. The union has at most $L/2+k/2$ vertices, with equality only if each component is a tree consisting of two copies of the same path and each edge is read exactly twice. Nonmaximal supports contribute $o(1)$ after normalization, since there are finitely many shapes at fixed total path lengths and moments. Each admissible pairing contributes one: the path has two orientations in the vertex-list count, and the normalization supplies the matching factor of two per pair. This is the independent Gaussian pairing rule and proves joint normality by moments.

For forest reads, expand each as ordered path factors and divide by $\prod_r m_r!$. The same argument applies, except that path factors from within one forest are vertex-disjoint and therefore cannot pair. These are precisely the Wick pairings for the indicated Hermite products. To avoid relying on moment determinacy of high-degree polynomials of Gaussians, compare each normalized forest read with the displayed Hermite product evaluated at $Y_{r,n}$: the same pairing argument applied to its square, its cross term and the polynomial's square shows the squared difference tends to zero. The mixed limits are therefore joint limits of polynomials of the already Gaussian-convergent reads.

It follows that $n^{d/2} B_{d,n}$ converges jointly for each fixed range of $d$ to
$$
     [z^d]\exp\!\left(\sum_{r\ge1}
           \left(\sqrt2 Z_r z^{2r-1}-z^{4r-2}\right)\right).
$$
This is a formal generating function: each coefficient uses finitely many lengths. At the third shell the limit is $\sqrt2 Z_2+(\sqrt2/3)\mathrm{He}_3(Z_1)$; at the fourth it is $2Z_1Z_2+\mathrm{He}_4(Z_1)/6$. Every odd shell $d=2r-1$ introduces a fresh independent Gaussian path read of length $2r$, first with variance two. For $r\ge2$, the following even shell contains its product with the triangle read. The leading triangle coordinate alone is not the whole joint fluctuation law. This does **not** assume that weak asymptotic independence bounds all possible predictors using the exact integer triangle count.

## Replay

Run `node replay.js`. It enumerates the permutation Fourier coefficients exactly through order seven and checks the shell-variance factors and their first limits. The fixed-depth and limit proofs above are analytic; the replay is not evidence for a claim about deterministic tournaments or the Chan–Pak spectrum.
