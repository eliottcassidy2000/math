# Four tetrahedra: the paired geometry and sharp Euler-product tail

December 10, 2026. Let \(S(N)=\prod_p s_p(N)\) be the four-term singular series for \(\Theta(v)=(v^3-v)/6\), with \(s_p\) the local probability density. This extends the [pointwise local product](pollock_four_tetrahedra_local_cubic_discriminant_20261210.md) and the critical-depth calculation discussed in the seminar. Define
\[
M_p=\max_{a\in\mathbb Z_p}s_p(a),\qquad
C=e^{2\gamma}\prod_p (1-1/p)^2 M_p.
\]
This constant is positive and the normalized Euler product converges absolutely. Then
\[
\max_{1\le N\le X} S(N)\sim C(\log\log X)^2.
\]
For independent Haar \(U_p\in\mathbb Z_p\), let \(S_\infty=\prod_p s_p(U_p)\). The empirical law of \(S(N)\) converges weakly to its law, and
\[
\lim_{u\to\infty}\frac{\log\log(1/\mathbb P(S_\infty>u))}{\sqrt u}=\frac1{\sqrt C}.
\]
These results describe the range and abundance of the arithmetic coefficient, not the number of actual four-term representations.

## Why exactly two prime-divisibility bonuses

Write \(g(v)=v^3-v\), target \(t=6N\), and pair the variables into sum/difference coordinates \((u,v),(w,z)\) over \(\mathbb F_p\), \(p\ge5\). The equation becomes \(3uv^2+3wz^2=4t-H(u)-H(w)\), where \(H(s)=s^3-4s\). For \(uw\ne0\) the number in \(v,z\) is
\[
p-\chi(-uw)+p\chi(-uw)\mathbf 1_{H(u)+H(w)=4t}.
\]
The first terms sum to \(p(p-1)^2\). Each single-zero axis contributes \(p(p-1)+O(p^{3/2})\): its character sum uses \(w(4t-H(w))\) up to a nonzero constant, nonsquare by its simple zero at 0 if \(t\ne0\), or at \(\pm2\) if \(t=0\). Both zero coordinates contribute \(p^2\mathbf 1_{t=0}\).

The remaining weighted curve sum \(\sum\chi(-uw)\) is \(O(\sqrt p)\) for \(t\ne0\). In fact the projective cubic \(H(u)+H(w)=4t\) is geometrically irreducible: any factorization has a line; no vertical, horizontal or infinity line is a component, and comparing coefficients on \(w=au+b\) gives \(b=0,\ a=-1,\ t=0\). Moreover \(-uw\) has a simple zero on this curve at \(u=0\) and a simple nonzero root \(w\) of \(H(w)=4t\); such a root exists even when the cubic in \(w\) has a double root. Thus the double cover is geometrically irreducible, and applying the Weil bound to the normalizations of the curve and cover gives the weighted estimate, uniformly by the bounded degrees. At \(t=0\) the curve is a line \(w=-u\) and a smooth conic \(u^2-uw+w^2=4\). The line contributes \(p-1\); on the conic the same cover estimate applies using a simple zero at \((0,\pm2)\). This yields a second \(p^2\) term exactly at \(t=0\). The two bonuses are therefore the collapsed pair-sum origin and the anti-diagonal line of the paired equation.

The prime-modulus count is \(p^3+2p^2\mathbf 1_{t=0}+O(p^{3/2})\). Higher conductors add \(O(p^{-2})\) to the normalized density uniformly, by the prime-power estimate in the linked local product (or by the nondegenerate four-dimensional critical balls). Thus uniformly
\[
s_p(a)=1+\frac{2}{p}\mathbf 1_{a\equiv0\bmod p}+O(p^{-3/2}).
\tag{1}
\]
The prime-power estimate also gives continuity (uniform convergence of finite-digit densities), and positivity at all primes follows from the nonsingular local construction. At 2 the exact density is \(15/16+\mathbf 1_{4\mid a}/4\); at 3 it is 1. In particular the sharp \(M_p\), if desired numerically, can be evaluated by the finite critical-depth tests; computing it is not necessary for the limit.

## Extremal targets

By (1) and Mertens, \(\prod_{p\le y}M_p=(C+o(1))(\log y)^2\). Uniformly for \(N\le X\), at \(y=\log X\) the remaining log product is \(o(1)\): the signed errors cost \(O(y^{-1/2})\) and the extra divisibility terms cost at most \(2\log X/(y\log y)\). This is the upper bound.

For the lower bound fix a large cutoff \(P\) and choose for each \(p\le P\) a fixed congruence class approaching its local maximum with total multiplicative error at most \(1-\epsilon\) from below. For \(P<p\le y\), require \(N\equiv0\bmod p\). This brings the intermediate product within \(\exp(-O(P^{-1/2}))\) of the product of the maxima, regardless of deeper digits. The total CRT modulus is \(\exp(O_P(1)+\vartheta(y))<X\) at \(y=\frac12\log X\) for sufficiently large \(X\). Choose the least positive representative. The tail product is at least \(\exp(-O(y^{-1/2}))\) uniformly, since its only first-order terms are nonnegative. Let \(P\) grow and \(\epsilon\) decrease after \(X\to\infty\).

## Typical and rare targets

Almost sure existence of the independent product follows from (1) because the expected absolute logarithmic tail is \(O(\sum_{p>y}(p^{-3/2}+p^{-2}))\). The same bound holds uniformly on positive integers through \(X\) since the empirical probability of division by \(p\) is \(\lfloor X/p\rfloor/X\le1/p\). Finite-prime CRT convergence, using continuity to reduce to finite digits, then gives the weak convergence.

For an upper tail bound take moment order \(y\) (real moment orders are allowed) and use
\[
\frac1y\log \mathbb E(S_\infty^y)\le
\sum_{p\le y}\log M_p+O(y^{-1/2}).
\]
Indeed at \(p>y\), the error contributes \(O(yp^{-3/2})\) to the log moment and the additional term is bounded by \((e^{2y/p}-1)/p\ll y/p^2\). The finite truncation bound passes by Fatou; no unproved moment-limit interchange is used. Set \(y=\exp((1-\epsilon)\sqrt{u/C})\). Markov then gives probability at most \(\exp(-c_\epsilon y)\) for large \(u\).

For a lower tail bound take \(y=\exp((1+\epsilon)\sqrt{u/C})\) and impose the same finite-depth approximation and divisibility conditions as in the CRT proof. Choose the fixed cutoff and precision so their multiplicative cost is smaller than the extra \((1+\epsilon)^2\) factor. The remaining tail is bounded below by \(\exp(-O(y^{-1/2}))\) almost surely. The event has probability \(\exp(-O_{P}(1)-\vartheta(y))\), hence is contained in \(S_\infty>u\) for all sufficiently large \(u\). Sending \(\epsilon\) to zero gives the matching double-log limit.

This ties the highly composite analogy to a quantitative theorem: the same primorial packing gives the deterministic maximal order and controls how rare those large coefficients are. The independent dyadic phase chart, once compatible, changes its fixed dyadic prefactor rather than the two odd-prime bonuses.
