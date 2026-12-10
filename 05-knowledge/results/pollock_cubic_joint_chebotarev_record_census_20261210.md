# How often joint cubic record levels occur

December 10, 2026. This upgrades [the Chebotarev polytope](pollock_joint_cubic_record_polytope_chebotarev_20261210.md) to a dyadic census. We use its uniform local action expansion and omit the same fixed set of small primes. No global representation estimate is used.

Write \(V(N)=(\log S_j(N))_j\), \(L=\log\log\log X\), and \(\mathcal P\) for the action polytope. Set
\[
 \rho(v)=\inf\{\alpha\ge0:v\in\alpha\mathcal P\}.
\]
Use \(+\infty\) if there is no such \(\alpha\). If a fixed measurable region \(U\) satisfies
\[
 0<r=\inf_{\overline U}\rho=\inf_{\operatorname{int}U}\rho<1,
\]
then its count \(C_U(X)=\#\{X<N\le2X:V(N)/L\in U\}\) satisfies
\[
 \frac{\log\log\log(X/C_U(X))}{\log\log\log X}=r+o(1).
\]
Equivalently its relative frequency is
\[
 \exp\big\{-\exp((\log\log X)^{r+o(1)})\big\}.
\]
The same proof gives the separate upper bound from the closure and lower bound from the interior without the regularity equality. All centers may be different.

## The tail estimate that turns feasibility into a census

Choose \(z=(\log X)/4\). From the local expansion, uniformly in the dyadic interval,
\[
 \|V(N)-V_{\le y}(N)\|
 \le K\sum_{y<p\le z}\frac{\mathbf1_{p\mid P(N)}}p
     +O(y^{-1/2}+1/\log\log X),\qquad
 P(N)=\prod_c (a_cN-b_c),
\]
using a fixed integral numerator \(a_cN-b_c\) per center \(c\). Ignore the finitely many exact exceptional targets. Indeed for \(p>z\) the rewarded primes divide \(P(N)\) with log product \(O(\log X)\), so their reciprocal mass is \(O(\log X/(z\log z))\). The vector errors are absolutely summable.

For \(x\) uniform among the integers in \((X,2X]\), all nonnegative exponential moments of the middle sum up to parameter \(t=y\) have the bound
\[
 \mathbf E\exp\!\left(y\sum_{y<p\le z}\frac{\mathbf1_{p\mid P(x)}}p\right)
 \le 3\prod_{y<p\le z}\left(1+\frac{k}{p}(e^{y/p}-1)\right)
 =O_k(1),
\]
where \(k\) is the number of centers. To see this, expand into squarefree divisors \(d\) of the product of primes through \(z\). Each has \(d\le X^{1/3}\), and the root classes modulo \(d\) number at most \(k^{\omega(d)}\). The normalized count per class is at most \(3/d\); the expansion has nonnegative coefficients. Finally use \(e^{y/p}-1\ll y/p\) and \(y\sum_{n>y}n^{-2}\ll1\). Thus a tail larger than \(b>0\) costs a relative frequency \(O(e^{-b y/K})\), once the uniform error is smaller than (say) \(b/2\), with a harmless change in \(K\).

Conversely, after prescribing all residue choices through \(y=(\log X)^{o(1)}\) in one modulus \(Q=\exp(O(y))=X^{o(1)}\), all but a fraction \(o(1)\) of its dyadic representatives have tail \(o(1)\) in probability. The conditional expectation of the middle sum is \(O(1/y + (Q/X)\log z)\): each \(p>y\) is coprime to \(Q\), and its hit proportion is \(O_k(1/p+Q/X)\) by CRT. Then Markov and the uniform error suffice. The same proof permits extra fixed powers of finitely many primes in \(Q\).

## The joint gauge

Use \(y=\exp((\log\log X)^\alpha)\) for \(0<\alpha<1\). All \(V_{\le y}(N)/L\) lie within \(o(1)\) of \(\alpha\mathcal P\), by the same class-by-class convexification as for the feasibility polygon. If \(\alpha<\inf_{\overline U}\rho\), the compact polygon is separated from \(\overline U\), so achieving \(U\) needs a tail \(\gg L\). The exponential moment bounds the frequency by \(\exp(-\gg y L)\). For any \(\beta>\inf_{\operatorname{int}U}\rho\) with \(\beta<1\), choose \(v\in\operatorname{int}U\cap\beta\mathcal P\). Use the cutoff with parameter \(\beta\), and prescribe its action mixture modulo \(p^3\) through \(y\) by partitioning each Chebotarev class by reciprocal mass. The normalized prefix tends to \(v\); the modulus is \(\exp(O(y))\), and almost every representative has negligible tail. The frequency is at least \(\exp(-O(y))\). Letting \(\alpha,\beta\) approach \(r\) proves the census.

For the two forms \((1,1,1,1)\) and \((1,1,1,2)\) at center zero, the rate at a point \((x_1,x_2)\) in the cone \(-x_1/2\le x_2\le x_1\) is
\[
 \rho(x_1,x_2)=\max\!\left\{(x_1-x_2)/3,\ (2x_1+7x_2)/15\right\}.
\]
Outside the cone it is infinite. This follows by dilation of the two non-origin supporting lines of the polygon. In particular, jointly asking for both exponents at least \(b\), \(0<b<5/3\), costs rate \(3b/5\), not the rarity of the first form's threshold alone (\(b/4\)). At \((b,b)\) the second functional is the active one. Points just northeast of \((b,b)\) satisfy the interior approximation needed above.

## Sharp leading constant for a directional threshold

Fix a direction \(u\) with \(H=h_{\mathcal P}(u)>0\). Let \(m_p\) be the supremum of the *exact* scalar local log \(u\cdot V_p\) over integer regular values of all forms (omit the finite set of critical values). Define
\[
 A_u=\lim_{y\to\infty}\left(\sum_{p\le y}m_p-H\log\log y\right).
\]
It exists: \(m_p\) differs by \(O_u(p^{-3/2})\) from the maximum directional action divided by \(p\), and [Mertens for Chebotarev sets](https://arxiv.org/abs/2103.14747), Theorem A, gives the class constants (pass from the logarithms of the products to the reciprocal sums by absolute convergence). For \(0<a<H\) and fixed \(b\in\mathbb R\), put
\[
 C_{u,a,b}(X)=\#\{X<N\le2X:u\cdot V(N)\ge a L+b\}.
\]
Then
\[
 \log\log\bigl(X/C_{u,a,b}(X)\bigr)
 \sim e^{(b-A_u)/H}(\log\log X)^{a/H}.
\]

For the upper bound take the cutoff with
\(\log y=e^{(b-A_u)/H-\epsilon}(\log\log X)^{a/H}\).
Even the sum of exact local maxima through \(y\) falls short by \(H\epsilon+o(1)\). The tail-frequency bound is \(\exp(-\gg_{\epsilon,u} y)\), giving the lower bound for the double log. For the reverse bound take \(+\epsilon\) in the cutoff. For each of the finitely many primes up to a fixed \(p_0\), choose a regular integer giving a local log arbitrarily close to \(m_p\) and preserve it by fixing its residue to sufficient depth. At regular values the density is locally constant: compactness of the fiber yields finitely many inverse-function boxes with one variable derivative nonzero; after refining they are disjoint and their pushforward densities are constant on a target ball. The compact complement misses a smaller target ball. For all other primes choose the maximizing first-order action modulo \(p^3\), losing in sum \(O_u(p_0^{-1/2})\). Choose \(p_0\) and the finite approximations so total loss is less than \(H\epsilon/2\). CRT fixes the prefix in modulus \(\exp(O(y))\); almost all its representatives preserve the remaining margin. Their frequency gives the upper bound for the double log. Let \(\epsilon\downarrow0\). This constant depends on the omitted prime bank, as it must for a threshold at fixed additive offset.

These are distribution results for the local products. Neither the record exponents nor these censuses establish pointwise Pollock representations.
