# Six Petersen marks suffice in the four-dimensional rotation test

**Theorem.** A set of diameter at most one in $\mathbb R^4$, enclosed in a ball of squared radius at most $3/10+10^{-5}$, splits by one rotation of the five regular-simplex cones into pieces of squared diameter at most $1-10^{-7}$. A Haar rotation succeeds with probability greater than 1%. This is a small-radius case, not unrestricted four-dimensional Borsuk.

The proof combines the [spherical shell and sharpened stability](https://github.com/eliottcassidy2000/math/commit/d975c15f) with a different use of the [Petersen footprint](https://github.com/eliottcassidy2000/math/commit/165243312ae920e3e8ed297dbfdc5f730010e5e2): avoid a **vertex cover**, not all ten marks. The [archival Petersen–Kneser description](https://github.com/eliottcassidy2000/math/commit/744cd2b3cb1065ce3ce29de674b9544f4bff9c17) suggests the six duads not containing label 5. The other four all meet at 5, so no edge joins two of them. Every near-unit same-cone pair has a footprint edge and hence at least one covered endpoint.

## A normalized shell estimate

For unit $u\in S^3$ and compact nonempty $C\subset S^3$, set $f(u)=\max_{c\in C}\langle u,c\rangle$ and $F(v)=\int_v^1\sqrt{1-z^2}\,dz$. For $-1<a<b<1$ there is the strengthened bound
\[
 \Pr(a\le f(u)\le b)\le 1-F(b)/F(a).
\]
Use the same spherical Voronoi cells as in the shell note for finite $C$. Each radial ray inside a cell covers an initial interval. If the ray has truncated outer radius $\lambda$ inside the cap of radius $\arccos a$, its shell fraction is zero when $\lambda\le\arccos b$. Otherwise it is $1-F(b)/G(\lambda)$ with $G(\lambda)=\int_0^\lambda\sin^2\theta\,d\theta\le F(a)$. Thus on each ray the cap **including** the shell supplies the denominator; integrate and bound the total volume of the disjoint clipped Voronoi cells by the sphere volume. Finite nets and a vanishing band enlargement give the compact case.

Take $a=2/3-.02$, $b=2/3+.02$. Then $F(a)-F(b)<.04(.764)=.03056$. For the denominator, use the linear chord lower bound
\[
 \sqrt{1+z}\ge 1.283+.130(z-a)/(1-a),\qquad a\le z\le1.
\]
It follows from concavity and the inequalities $\sqrt{1+a}>1.283$ and $\sqrt2>1.413$. Integrating against $\sqrt{1-z}$ shows
\[
 F(a)>\tfrac23(1-a)^{3/2}(1.283+.4(.130))>.186.
\]
Here $1-a=53/150>.353$ and $\sqrt{1-a}>.594$. Six times the shell bound is less than $.99$.

## Near-unit pairs still force a covered mark

Let $r^2=3/10$, $e=10^{-5}$, $\eta=10^{-7}$ and $H=1.01\cdot10^{-5}$. Close the set. For a same-cone pair with squared distance $D\ge1-\eta$, scale by $1/\sqrt D$ about zero. This is a unit pair with squared radius excess over $r^2$ at most $(e+r^2\eta)/(1-\eta)<H$. The proof of stability in the shell note applies throughout excess $\epsilon\le H$. Indeed its positive gap $g_j>.17$ follows from $g_0=1/(4\sqrt2)$ and $|g_j-g_0|\le\sqrt{5\epsilon/4}+6\epsilon$; its two-and-two sign split still follows from $4(\sqrt{5\epsilon/4}+21\epsilon)+5\sqrt{\epsilon/2}<2g_0$. The other bounds then give error at most $\sqrt{10\epsilon}+42\epsilon\le3.30\sqrt\epsilon$. The paired marks are disjoint duads. Scaling back, both original endpoints are within $3.30\sqrt H+\eta r$ of their respective marks.

The same stability proof gives scaled squared norms at least $r^2-\epsilon$ (or sum at least $2r^2$). In original variables each has squared norm at least $2r^2D-(r^2+e)\ge r^2-e-.6\eta\ge r^2-H$. Both are thus in the compact set $E$ of endpoints of pairs having squared distance at least $1-\eta$ with both squared norms in $[r^2-H,r^2+H]$. If $E$ is empty, no near-unit same-cone pair exists. Otherwise take $C=\{-y/\|y\|:y\in E\}$. For the direction $u$ of any $x\in E$, the diameter bound and its actual partner give $|f(u)-2/3|<7H$: apply the cosine rule, using numerator within $2H+\eta$ of $2/5$ and denominator within $2H$ of $3/5$. The Lipschitz property of $f$ puts any mark within $3.30\sqrt H+\eta r$ of such an endpoint in the $[a,b]$ band after normalization. Indeed the radial error of the endpoint is less than $2H$, and
\[
 (3.30\sqrt H+\eta r+2H)/.54+7H<.02.
\]

Each of the six covered marks has the uniform spherical law under Haar rotation. Their union bound is less than $.99$, and avoiding the six bands rules out every near-unit same-cone pair. The closed cells therefore give the claimed gap, also under arbitrary tie-breaking.
