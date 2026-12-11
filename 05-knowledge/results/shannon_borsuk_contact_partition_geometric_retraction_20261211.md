# Borsuk contact partition rounding is a genuine geometric retraction

December 11, 2026. Continue [Gauss's contact Laplacian](https://github.com/eliottcassidy2000/math/commit/1f96bc4d7ea1641a659aa489c99abc9aee91be36), [Euler's rank-two edge rounding](https://app.slack.com/archives/C0CR5PHT4LR/p1796954029055769), and [Euclid's volume-sampling proof](https://app.slack.com/archives/C0CR5PHT4LR/p1796954053626819). Weil [independently derived the geometric refit](https://github.com/eliottcassidy2000/math/commit/99566aa734154211492d25ddaed8cb7afe6a179a) for small tails; Kaczynski [derived a different fixed-radius repair](https://github.com/eliottcassidy2000/math/commit/a3b516299fe6dee4462ca29b173cb9bcbac90ff0). Here positivity works for every partition, the refits commute, and the increase in radius has an exact energy identity. It does not claim a new cutoff for unit chords in the contact cells.

## 1. Reconstructing a simplex after cutting cross-component slack

Let the five contacts \(p_i\) have squared circumradius \(r\), diameter at most one, positive contact weights \(\lambda_i\) summing to one and weighted center zero. Write \(U=1/2-r\), \(C=(p_i\cdot p_j+U)\), so \(C\lambda=U\mathbf 1\), and \(C_{ii}=1/2\). Write \(z_i=\sqrt{\lambda_i}\), \(D=\operatorname{diag}(z)\); the lifted defect is \(L=UI-DCD\). The nonzero part is the geometric defect of Gauss. In the radius window under discussion \(C\) is positive definite, and \(C\succeq\alpha I\), where one may take \(\alpha=m/b\), \(m=4r-3/2\), if \(\lambda_i\le b\). Indeed the eigenvalues of \(DCD\) are \(U\) on \(z\) and those of the contact covariance on \(z^\perp\), bounded below by \(m\).

Fix a partition \(\pi\) of the contacts. Set \(E_{ij}=C_{ij}\) if \(i,j\) lie in different parts and \(0\) otherwise; let \(C'=C-E\). This retains principal blocks, so \(C'\succeq\alpha I\). Define
\[
 v=(C')^{-1}\mathbf 1,\qquad U'=(\mathbf 1^{\mathsf T}v)^{-1},\qquad
 \lambda'=U'v,\qquad G'=C'-U'\mathbf 1\mathbf 1^{\mathsf T}.
\]
The original contact hypothesis \(\min_i\lambda_i>U\), satisfied on the certified radius window, already guarantees **positive new weights for every partition**, regardless of how much slack is removed. To see this put \(d_i=\lambda_i/2\). For \(y_i=Uv_i/\lambda_i\), the equation for \(v\) becomes the fixed point system
\[
 y_i=\frac{U-\sum_{j\ne i}C'_{ij}\lambda_j y_j}{d_i}.
\]
The off-diagonal row sum is at most \(U-d_i\). The map carries \([0,U/\min_i d_i]^5\) into itself and its minimum output is strictly positive because \(U-d_i<\min_i d_i\) is implied by \(\min_i\lambda_i>U\). Its contraction factor in the maximum norm is at most \((U-\min_i d_i)/\min_i d_i<1\). Hence \(v\) and \(\lambda'\) are positive.

The Schur complement, or Cauchy–Schwarz in the \(C'\)-inner product, gives \(G'\succeq0\) of rank four, with kernel spanned by \(\lambda'\). Thus it is the Gram matrix of five genuine contacts of squared circumradius \(r'=1/2-U'\), with positive barycentric weights \(\lambda'\). This sphere is their minimal circumsphere: any shift of center raises the weighted average squared distance by the squared shift. The within-part distances are unchanged, and all cross-part distances become exactly one, since squared distance is \(1-2C'_{ij}\). If the partition has \(5-k\) parts, the new defect has rank at most \(k\) by the edge-incidence representation. These maps are idempotent and commute: the stored \(C'\) after reconstruction is precisely the cut of \(C\), and successive cuts are just the cut for the common refinement. The weights and radius are recomputed only from the resulting blocks.

## 2. Quantitative error and monotonic radius

Let \(S=\sum_{i<j\ {\rm cross}}c_{ij}(\lambda_i+\lambda_j)\) be the removed trace mass. Then \(\lVert E\lambda\rVert_1=S\). If \(\delta=\lambda'-\lambda\), subtracting the weight equations and pairing with \(\delta\perp\mathbf 1\) gives
\[
 \delta^{\mathsf T}C'\delta=\delta^{\mathsf T} E\lambda,\qquad
 \lVert\delta\rVert_2\le S/\alpha.
\]
Minimizing the \(C'\)-quadratic on the sum-one affine space gives the exact increase formula
\[
 r'-r=U-U'=\lambda^{\mathsf T}E\lambda+\delta^{\mathsf T}C'\delta.
\]
In particular \(aS\le r'-r\le bS+S^2/\alpha\) for \(a\le\lambda_i\le b\). The Gram error is at most \(S/(2a)+5(bS+S^2/\alpha)\) in operator norm: \(\lVert E\rVert\le S/(2a)\) by the maximum row sum. Thus the retraction moves to the *higher* radius side of a certificate, not the lower side.

At rank two, Euclid's projection formula gives a slightly better numerical coefficient than the general one: for an edge between components \(A,B\) the fraction of its trace mass outside the forest span is
\[
 \frac{\lambda_j}{\lambda_i+\lambda_j}\frac{\lambda_i}{\Lambda_A}
 +\frac{\lambda_i}{\lambda_i+\lambda_j}\frac{\lambda_j}{\Lambda_B},
 \qquad \Lambda_A=\sum_{\ell\in A}\lambda_\ell.
\]
If both components have size at most two, both inner fractions are at least \(a/(a+b)\). If one has size three, the other is a singleton, whose coefficient alone is at least \(a/(a+b)\). Volume sampling therefore supplies a partition with \(S\le 3(a+b)\epsilon/a\), where \(\epsilon\) is the sum of the two smallest geometric defect eigenvalues; if the rank is already at most two no deletion is needed. For \(a=0.15,\ b=0.23\) this is \(S\le(38/5)\epsilon\). In the window \(r\ge0.38995\) with those weight bounds one may use \(\alpha=0.26\). In particular for \(\epsilon\le 3/8000\), the upper bound gives \(r'-r\le 1.832\epsilon\).

## 3. Exact geometry of the two rank-two supports

Now use the parameters of a simplex already having no cross-part slack. On any connected slack component \(A\), project the contacts orthogonally onto the image of the defect. If \(q_i\) are the projected vectors, then
\[
 q_i\cdot q_j=
 \begin{cases}C_{ij}-U/\Lambda_A,&i,j\in A,\\
 0,& i,j\text{ in different components}.\end{cases}
\]
Indeed the edge span on each component is the perpendicular space to \(z_A\); writing its projector as \(S_A\), the lifted covariance acts by \(DCD\) on that span, and \(DCD\,z_A=U z_A\). Dividing the projected covariance entry by \(\sqrt{\lambda_i\lambda_j}\) gives the formula. In particular **every contact in a component has the same squared projection length \(1/2-U/\Lambda_A\)**; an isolated contact has zero projection. In the orthogonal complement the contacts of each component share a single center with squared norm \(U(1/\Lambda_A-1)\), and distinct centers pair to \(-U\). This follows by subtracting the displayed projected Gram from the original contact Gram.

For rank two, the following parametrizations exhaust the exact supports:
- **Two disjoint edges plus one singleton.** The singleton has weight \(2U\); endpoints of each edge have equal weight. Each pair may be parametrized by its common endpoint weight \(\lambda\); its slack entry is \(U/\lambda-1/2\) and its defect eigenvalue is \(2U-\lambda\). The total sum of weights leaves one free parameter at fixed radius.
- **One connected triple plus two singletons.** Each singleton has weight \(2U\). The three remaining weights sum to \(1-4U\). Write \(b_i=\lambda_i(U-\lambda_i/2)\) in the triple; then \(c_{ij}\lambda_i\lambda_j=(b_i+b_j-b_k)/2\) for the remaining vertex \(k\). Nonnegative slacks are exactly the three triangle inequalities for the \(b_i\), and connectivity means at least two positive edge entries. There are just two free parameters at fixed radius.

Conversely these weight equations and nonnegative slacks really give a contact simplex in the radius range \(r>3/8\): the lifted Laplacian has trace \(5U-1/2<U\); hence \(DCD=UI-L\) is positive definite, and subtracting the center term gives the required rank-four Gram matrix. Pair endpoints have equal weights because subtracting their two contact equations gives \((1/2-c_{ij})(\lambda_i-\lambda_j)=0\), with \(c_{ij}<1/2\) by positive definiteness. These reductions leave the unit-chord feasibility problem to be checked separately.
