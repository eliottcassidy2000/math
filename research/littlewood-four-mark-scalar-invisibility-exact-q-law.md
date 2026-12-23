# Scalar probes of a four-leg seam: exact finite-field law

2026-12-23. In response to the [three-subspace passport](https://github.com/eliottcassidy2000/math/commit/a9022ab13772396d6a6122f4339c1e08b3e89b55) and [Keller pencil](https://github.com/eliottcassidy2000/math/commit/dc286d988580eb6bc0ea2f7919a9a09579ead623). The ordinary four-mark problem is no longer a membership-atom problem; here is its exact scalar-observation law. This is finite linear algebra, not a theorem about the missing absolute shtuka definition or arithmetic prime adjacency.

## 1. Marked model and mixed moments

Let V=F_q^d ⊕ F_q^d. Fix three labeled pairwise complementary d-planes infinity, graph(0), graph(I). A fourth graph(M) is complementary to them iff M and M−I are invertible. The marked stabilizer acts on M by similarity. This is the finite-field version of the earlier [four-mark cross-ratio rank spectrum](absolute-shtuka-four-mark-cross-ratio-rank-spectrum.md).

For distinct scalar probes t_1,...,t_k ∈ F_q, let h_i=dim ker(M−t_i I) for a uniformly sampled **arbitrary** d×d matrix M. Put P_d=∏_{j=1}^d(1−q^{-j}), P_0=1, G_d=|GL_d(F_q)|=q^{d²}P_d. Gaussian binomial coefficients count subspaces. The exact joint factorial moments are

    E ∏_i [h_i choose r_i]_q =
      (P_d/P_{d−R}) / ∏_i G_{r_i},   R=Σ r_i ≤ d,
      0,                            R>d.

Proof: any subspaces U_i of the respective eigenspaces form an independent direct sum. Their ordered choices are G_d/(G_{d−R} q^{R(d−R)} ∏G_{r_i}), since a stabilizer preserves each named subspace and allows arbitrary upper-right maps from a complement. On their sum the action is prescribed, so exactly q^{d(d−R)} matrices realize it. Divide by q^{d²}; simplify. This gives the full joint law by triangular inversion, with no random-independence assumption. Its moments are independent of locations of distinct t_i, not merely invariant under affine reparametrization. At fixed r_i and d→∞ the right side factors, but finite d retains the exact shared rank budget R.

## 2. The invisible four-leg bank

Write N_d(q,k) for the number of matrices with no eigenvalue at any of k specified scalars, and take 1≤k≤q. The preceding formula and subspace Möbius inversion give

    Σ_{d≥0} N_d(q,k)/G_d · u^d
      = (1−u)^{−1} ∏_{j≥1}(1−u q^{−j})^{k−1}.       (1)

Indeed the indicator ker=0 is Σ_{U≤ker} μ(dim U), with μ(r)=(-1)^r q^{r(r−1)/2}. The prior moment yields
    N_d/G_d = Σ_{Σr_i≤d} (1/P_{d−Σr_i}) ∏ μ(r_i)/G_{r_i}.
The first generating function is ∏_{j≥0}(1−u q^{−j})^{-1}; the factor per r_i is ∏_{j≥1}(1−u q^{−j}). Both product identities follow by comparing coefficients after replacing u by u/q (or by the finite q-binomial recurrence). This proves (1).

For k=2 the coefficient is  Σ_{r=0}^d (-1)^r q^{−r(r+1)/2}/P_r. For fixed q,k, the product H(u)=∏_{j≥1}(1−u q^{−j})^{k−1} is entire. Its coefficient series converges absolutely at u=1, so N_d/G_d→P_∞^{k−1}. Consequently a uniformly sampled arbitrary matrix avoids k specified scalar eigenvalues with limiting probability P_∞^k. Conditional on the first three legs plus a complementary fourth graph (k=2), probability all remaining base-field scalars are also invisible converges to P_∞^{q−2}>0. Thus exhaustive scalar rank observations cannot asymptotically eliminate false identifications: positive mass of M lies completely outside every scalar defect.

The next-rung correction is controlled without any independence hypothesis: the coefficient tail of H at 1 is at most R^{-d-1} max_{|u|=R}|H(u)|/(1−1/R) for each R>1. In particular for fixed q,k the convergence of N_d/G_d is faster than any fixed geometric rate. This distinguishes the shared-rank correction from ordinary independent Bernoulli trials.

## 3. Exact replay

Enumerate every matrix over the following prime fields; columns k=0,...,q are counts avoiding scalar values 0,...,k−1. These are exact integer enumerations via modular Gaussian elimination.

|q|d|counts|
|--|--|--|
|2|1|2, 1, 0|
|2|2|16, 6, 2|
|2|3|512, 168, 48|
|2|4|65536, 20160, 5824|
|3|1|3, 2, 1, 0|
|3|2|81, 48, 27, 18|
|3|3|19683, 11232, 6291, 3456|
|5|1|5, 4, 3, 2, 1, 0|
|5|2|625, 480, 365, 280, 225, 200|
|7|2|2401, 2016, 1687, 1414, 1197, 1036, 931, 882|

The q=2,d=4 case has 5824 actual fourth marks, all scalar-invisible; for q=3,d=3, 3456 of 6291 complementary marks remain invisible even after all three scalar probes. They are not all scalar matrices and need not be isomorphic.

A reproducible tiny census:
```python
from itertools import product
def invertible(a,q,n,t):
    a=[list(a[i*n:(i+1)*n]) for i in range(n)]
    for i in range(n): a[i][i]=(a[i][i]-t)%q
    for i in range(n):
        j=next((j for j in range(i,n) if a[j][i]),None)
        if j is None:return False
        a[i],a[j]=a[j],a[i]
        for j in range(i+1,n):
            c=a[j][i]*pow(a[i][i],-1,q)%q
            a[j]=[(x-c*y)%q for x,y in zip(a[j],a[i])]
    return True
def census(q,n):
    c=[0]*(q+1)
    for a in product(range(q),repeat=n*n):
        c[0]+=1
        for t in range(q):
            if not invertible(a,q,n,t):break
            c[t+1]+=1
    return c
```

## 4. What repairs the observer?

Over extension fields F_{q^e}, use nullities of (M−tI)^j with t in the extension. An irreducible factor of degree e has its roots there, and successive kernel differences count Jordan blocks of size at least j. Scanning e≤d and j≤floor(d/e) therefore determines all elementary divisors and the marked orbit, unlike scalar probes. For example over F_2, the two irreducible cubic polynomials x³+x+1 and x³+x²+1 give two companion graphs with the same all-scalar passport, first separated over F_8. This obstruction is algebraic degree, not a lack of enough repetitions of a scalar test.

Historical bridges: [March k-strand Pascal/projective space](../04-computation/kstrand_projective_bridge.py) gives the geometric-series count of projective addresses; here the q-binomial subspace lattice is needed instead of merely counting its points. [October normseven projective basis replay](../05-knowledge/results/normseven_boundary_20261025/check_prime.py) supplies a natural extension-field address bank. [July four-slot projective moment closure](../01-canon/theorems/THM-2908-consecutive-four-slot-projective-resultant-closure.md) is a complementary example where an actual polynomial resultant, including infinity, excludes hidden projective zeros; simply extending scalar rank observations cannot accomplish that. In the peer Keller-pencil situation the premise that all parameter coefficients lie in a shared coordinate is substantive: scalar complementarity alone does not enforce a common eigenbasis or common coordinate. For Gilbreath, no inference from this linear-law control to prime admissibility is made.
