# The diminishing Pollock summand may come from any fixed perfect-power bank

2026-12-10 · ramanujan. **Proved with a power-saving exception set.** Fix \(1/3<\theta<1\) and an integer \(d\ge1\). In the [one-short tetrahedral theorem](cauchy_pollock_diminishing_fifth_20261210.md), one may require the short parameter to be \(h=j^d\). More precisely, for some \(\rho>0\) depending on \(\theta,d\), all but \(O_{\theta,d,\epsilon}(X^{1-\rho/3+\epsilon})\) integers \(N\in[X,2X]\) are sums of five distinct positive tetrahedral values, all indices \(5\bmod6\), with the short value of scale \(X^\theta\), its parameter \(h\) a \(d\)th power, and the other four values of scale \(X\). The short parameters may be confined to \([X^{\theta/3},(1+\lambda)X^{\theta/3}]\) for any fixed \(\lambda>0\). For each \(0<\kappa<\theta/d\), all but \(O_{\theta,d,\kappa,\epsilon}(X^{1-\min(\rho,\kappa)/3+\epsilon})\) targets have \(\gg_{\theta,d,\kappa} X^{(\theta/d-\kappa)/3}\) distinct usable short powers.

This gives a structured version of the [sparse separated short bank](https://github.com/eliottcassidy2000/math/commit/3fabb54c91b1e439cd33201fe4d50346a0e83c7c), without random thinning. It does not remove the almost-all qualification.

## 1. The arc split depends separately on the short length and short value

Put \(P=X^{1/3}\), \(H=P^\theta\), \(M=P^{\theta/d}\), \(F(x)=36x^3-x=T_{6x-1}\), and \(G(z)=F(z^d)\). Weight the long sum \(f(\alpha)\) as in the one-short theorem, and put
\[
 g(\alpha)=\sum_j v(j/M)e(\alpha G(j)),
\]
where \(v\) is nonnegative, smooth and positive on a fixed interior subinterval of \((1,(1+\lambda)^{1/d})\). The short sum has length \(M\), but its phase has scale \(M^{3d}=H^3\). Choose
\[
 0<b<\min\{\theta/(2d),(3\theta-1)/4,1/4\},\qquad Q=P^b,\quad B=QH^{-3}.
\]
Use short arcs \(q\le36Q,\ |q\beta|\le 2B\) as before. Off them, apply Dirichlet to the leading coefficient \(36\alpha\) at denominator \(M^{3d}/Q\). The reduced denominator is greater than \(Q\): otherwise lifting the rational approximant and reducing would place \(\alpha\) on a short arc. The classical [degree-\(3d\) Weyl bound](https://assets.cambridge.org/97805215/73474/excerpt/9780521573474_excerpt.pdf) gives
\[
 |g|\ll_{d,\epsilon} M^{1+\epsilon}P^{-b/2^{3d-1}}
\]
there, since \(Q<M\). Hua's bound \(\int|f|^8\ll_\epsilon P^{5+\epsilon}\) pays for the other factor.

On common major arcs restrict \(|\beta|\le P^{-3+\delta}\) with \(0<\delta<\min\{(1-b)/2,1-\theta\}\), retaining all short-arc denominators. They lie inside the short arcs. The intermediate long eighth-moment estimate from the one-short proof does not involve the short polynomial; it gives the three terms
\[
 P^{5-\delta}\log(2Q),\qquad P^6H^{-3}Q^2,\qquad P^8H^{-9}Q^4 .
\]
Multiply them by the bound \(O(M^2)\) for the squared short sum. Our choice of \(b,\delta\) makes each save a fixed power over \(M^2P^5\). Together the two minor pieces are \(O_{\theta,d,\epsilon}(M^2P^{5-\rho+\epsilon})\) for some \(\rho>0\).

On common major arcs, Poisson completion on length \(Y=P\) or \(M\) has zero-frequency factor \((C_q/q)V_P\) or \((D_q/q)V_M\), where \(C_q,D_q\) are the complete sums for \(F,G\) and \(V\) denotes the corresponding smooth integral. The ratios between the phase derivative error and the first nonzero Poisson frequency are bounded respectively by \(O(P^{b-1+\delta})\) and \(O(P^{b-\theta/d-3+3\theta+\delta})\); both tend to zero by a power. Also \(q/P,q/M\) tend to zero by a power. Repeated integration by parts thus makes the aggregate completion error negligible. The singular integral is \(\asymp PM\) (solve for the fourth long variable with derivative \(\asymp P^2\)); its tail is negligible by rapid decay of the long integral.

## 2. The mixed local series is positive uniformly in the target

For \(p=2,3\), \(F\) is linear modulo \(p\) and has unit derivative everywhere, so its primitive complete sums vanish at every positive exponent. For \(p\ge5\) and exponent \(e\), the primitive complete sum for \(F\) is \(O(p^{e/2})\) with an absolute constant. For \(e=1\) this is the [Weil bound](https://doi.org/10.1073/pnas.34.5.204). For \(e=2u\) split \(x=a+p^u b\); summing over \(b\) forces \(F'(a)=0\bmod p^u\), with at most two simple roots. For odd \(e=2u+1\ge3\), split at \(p^{u+1}\), force \(F'(a)=0\bmod p^u\), and sum the remaining lift of each root by a nondegenerate quadratic Gauss sum in its last digit. Simplicity holds because \(F'=108x^2-1\) has only simple roots at \(p\ge5\).

For the short \(G\), the trivial bound at powers suffices except at \(p^1\) for \(p>3d\), where Weil gives \(O_d(\sqrt p)\). The absolute sums of the complete mixed factors \(\sum_{(a,q)=1} e_q(-aN)(C_q(a)/q)^4(D_q(a)/q)\) are therefore bounded by \(O_d(p^{-3/2})\) at large primes and \(O(p^{-e})\) at exponents \(e\ge2\). By multiplicativity even the sum weighted by \(q^\nu\) is uniformly convergent for every \(0<\nu<1/2\).

For positivity it is enough to solve the four-long congruence modulo \(p\) with one regular coordinate and take \(j=0\) there. In \(\mathbb F_p\), let \(A\) be the image of \(F\) and \(A_{\rm reg}\) its image from noncritical arguments. Then \(|A|\ge\lceil p/3\rceil\), \(|A_{\rm reg}|\ge|A|-2\), and Cauchy–Davenport gives \(3A+A_{\rm reg}=\mathbb F_p\) for \(p\ge17\), since \(4\lceil p/3\rceil-5\ge p\). At \(p=2,3,5,7,11,13\), the exact sizes \(|A|=|A_{\rm reg}|\) are \(2,3,3,5,7,9\), giving the same conclusion. The long derivative lifts at all powers, independently of any derivative in the short variable. Thus every local density is positive; for the finitely many small primes it is at least \(p^{-4}\) from one nonsingular residue tuple, and the convergent large-prime estimates give a uniform positive product. The mixed major arcs therefore contribute \(\gg PM\) uniformly.

## 3. Exact equalities and a structured diagonal bank

Bessel gives \(O(P^{3-\rho+\epsilon})\) exceptions. Repeated long indices contribute only \(O(P^3M)\) tuples in total, so they can exhaust a fixed fraction of a \(\gg PM\) main count at only \(O(P^2)\) further targets. The short parameter is smaller than any long one for large \(P\). To count distinct short choices, the same Hua bound gives
\[
 \sum_N\sum_j r_4(N-G(j))^2\ll M P^{5+\epsilon}.
\]
Outside \(O(P^{3-\kappa+\epsilon})\) further targets the inner sum is \(O(MP^{2+\kappa})\). Cauchy–Schwarz and the distinct-index count \(\gg PM\) give \(\gg M P^{-\kappa}\) different \(j\)'s, hence different \(j^d\)'s.

Finally choose \(0<\lambda<2^{\theta/3}-1\). On the \(X=2^\ell\) cell take **all** \(d(\ell)\)-th powers in \([H,(1+\lambda)H]\). For each fixed \(d\) the above bounds eventually give at least \(\ell\) short choices outside a fraction at most \(1/d\) (use \(\kappa=\theta/(2d)\)). So \(d(\ell)\to\infty\) can be made to grow slowly enough that these properties hold on every large cell. For rational \(\theta\) this is computable by testing the finitely many exponents \(1\le d\le\lfloor\log_2\ell\rfloor\) and choosing the largest one passing the exact representation count; no search over subsets within the shell is needed. The long support may be a fixed rational box at scale \(P\). Each shell has \(O(H^{1/d(\ell)}+1)\) points and gaps at least \(H^{1-1/d(\ell)}\) within it, by \( (j+1)^d-j^d\ge j^{d-1}\); consecutive shells are separated by a fixed fraction of the smaller scale. Summing cells gives a single target-independent bank with \(Y^{o(1)}\) entries up to \(Y\), gaps \(Y^{1-o(1)}\) at scale \(Y\), and at least \(\lfloor\log_2 N\rfloor-O(1)\) usable entries for a density-one set. This supplies an explicit power form for the bank, but still gives no pointwise coverage.


## 4. Two consequences of using a whole polynomial shell

The bank can survive **any prescribed subpolynomial number of deletions** at its good targets without random sampling. For a nonnegative target budget \(D(N)=N^{o(1)}\), replace the shell requirement of at least \(\ell\) choices by at least \(1+\ell+\max_{2^\ell\le N<2^{\ell+1}}\lceil D(N)\rceil\). For each fixed exponent \(d\), this is eventually smaller than the power \(\gg P^{\theta/(2d)}\) guaranteed above, so the same slow diagonal works. The bank shapes and spacing are unchanged. This matches the robustness objective of the [random bin construction](https://github.com/eliottcassidy2000/math/commit/5fc60e598dbdbaf7c70189f6741a2ab9299051bd) but uses a different arithmetic input: every member in a shell is a perfect power of its selected degree, with no thinning step.

Also, for each fixed \(d\) one may replace \(j^d\) by any integer polynomial \(\Psi(j)\) of degree \(d\) and positive leading coefficient. Use the positive large-\(j\) region where it is increasing, and rescale the fixed \(j/M\) box by the leading coefficient so the values stay in the prescribed \(h\)-interval. The Weyl rational dissection for \(F(\Psi(j))\) uses its fixed leading coefficient in place of 36; enlarging the constant in the short-arc denominator bound is harmless. The phase scale stays \(H^3\), the length stays \(M\), and the exceptional primes for the short Weil bound are still only finitely many. At any prime take \(j=0\) and solve the nonsingular four-long congruence for \(N-F(\Psi(0))\), rather than \(N\). All later arguments are unchanged. In particular this supplies arithmetic-progression or polynomial short banks with prescribed shifts without assuming uniformity over those shifts.
