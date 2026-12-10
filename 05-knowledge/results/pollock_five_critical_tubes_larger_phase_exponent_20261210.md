# Five tetrahedra: prescribed critical tubes reach the exponent 1/12

December 10, 2026. The [full CRT-weighted phase law](https://github.com/eliottcassidy2000/math/commit/96c0692ccd234fe97aaafa46272a4b913f4b75d4) proves a joint result below \(1/21\). Its weighted average deliberately discards the gain afforded by a particular phase's common content. Retaining that gain gives a different, stronger conditional result: **a fixed fully critical phase can be imposed to modulus \(X^\eta\), \(\eta<1/12\), for almost every target in its required congruence class.** This does not extend the joint all-phase law past \(1/21\).

Use \(f(t)=4t^3-t\), \(n=3N\) and the same fixed smooth positive-index weight as in the full law. Let \(p\ge5\) have critical roots of \(f\) in \(\mathbf Z_p\). Choose independently five critical roots \(a_i\) (repetitions allowed), and put \(R=p^k\), \(c_i=a_i\bmod R\). The vector \(c\) restricts each of the five indices to its designated root mod \(R\). Set
\[
 {\cal T}=\{X<N\le2X: 3N\equiv \sum_i f(a_i)\pmod{R^2}\}.
\]
This congruence is necessary for the phase and \(|{\cal T}|=X/R^2+O(1)\). For each fixed \(\eta<1/12\), uniformly for \(R\le X^\eta\) and for every such choice of five critical roots, all but a power-saving fraction of \({\cal T}\) have a positive weighted representation in the designated phase. More precisely, for \(\epsilon>0\) and \(0<\lambda\le1\), the number in \({\cal T}\) with relative error \(>\lambda\) from the positive local-density main term is
\[
                 O_\epsilon(\lambda^{-2}X^{5/6+\epsilon}).
\]
All constants are independent of \(p,k\) in this range. For instance, \(p=11\) has two simple critical roots lifting \(1,-1\).

## Keep the content in the fixed-vector Fourier estimate

For a fixed general vector \(c\bmod R\), let \(D=\prod_{p^a\Vert R}p^{\min(a,\min_i v_p(f'(c_i)))}\). The required orbit is the single congruence \(3N\equiv\sum f(c_i)\pmod{RD}\); in the critical case \(D=R\) and, since \(f'(a_i)=0\), reducing \(f(c_i)\) modulo \(R^2\) gives the same value as \(f(a_i)\). Within that orbit the divided phase polynomials are
\[
 H_i(y)=\frac{f(Ry+c_i)-f(c_i)}{RD},\qquad
 M'=\frac{3N-\sum_i f(c_i)}{RD}.
\]
Their common cubic leading coefficient is \(4R^2/D\); \(N\mapsto M'\) is injective. At a fully critical prime the local normalized phase is a unimodular five-variable quadratic after a \(p\)-adic change of variable, so its density is bounded above and below uniformly for all \(M'\). This follows also from the [quadratic recursion](https://github.com/eliottcassidy2000/math/commit/10cf5dba): the error at the first level is \(O(p^{-2})\), and the singular branch recurs with weight \(p^{-3}\). At the other primes the local factors are those of the original unconditioned problem. The real factor scales by \(D/R^4\). In particular the full main term is positive and
\[
                       B_c(N)\asymp D Z^2/R^4,\qquad Z=X^{1/3}.
\]

Use the fixed-vector Poisson, complete-sum and eighth-moment bounds from the full law with \(P=Z/R,\ U=P^{1-\delta},\ L=R^2/D\). For full content \(D=R\), even at the enlarged range \(R\le X^\eta,\eta<1/12\), both \(L/U<1\) (take \(\delta\) sufficiently small) and \(U<P\) hold with polynomial slack. The phase divided by \(LP^3\) still has exactly the earlier uniform real profile. The complete-sum bounds did not depend on \(R\), and the divisor proof still sees coefficients and frequencies bounded by powers of \(X\). Hence the major relative error is \(O(U^{-1/2+o(1)})\), and the summed squared minor coefficients are
\[
             O_\epsilon(P^{7+\epsilon}X^\epsilon R D^{-1/2}U^{-1/2}).
\]
The only change from the joint result is that we do **not** sum over \(R^5\) vectors or average over their model probabilities. Dividing by the square of the phase's own main term, \(\asymp D^2P^4/R^4\), bounds its summed squared relative minor error by
\[
             O_\epsilon(X^{5/6+\epsilon}(R/D)^{5/2}).
\]
The harmless slack from \(\delta\) is absorbed into \(\epsilon\). At full content this is \(O_\epsilon(X^{5/6+\epsilon})\). The squared major relative error summed over \({\cal T}\) is \(O((X/R^2+1)U^{-1+o(1)})\), which is smaller. Markov gives the asserted bound. In particular, taking \(\lambda=X^{-\gamma}\) and \(\epsilon,\gamma\) sufficiently small relative to \(1/6-2\eta\) gives both relative \(o(1)\) and a power-saving exceptional fraction.

More generally, the same calculation on any nonempty progression where \(L/U\) has polynomial slack gives the conditional mean-square minor bound \(O_\epsilon(X^{-1/6+\epsilon}R^{7/2}/D^{3/2})\), provided the congruence has \(\asymp X/(RD)\) targets. If \(3\mid R\), the size of a nonempty progression has the same order, with at most an extra factor 3, because \(D\) is prime to 3. This records the continuum from ordinary phase selection to critical selection as the content grows. Full content is also available over composite \(R\) prime to 6 whenever every prime dividing \(R\) supports a critical root and each coordinate is chosen critical at every prime. The same proof uses the CRT congruence modulo \(R^2\) and the uniformly bounded product of quadratic densities, since each quadratic factor differs from 1 by \(O(p^{-2})\).
