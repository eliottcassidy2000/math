# Effective cancellation against rational probes, and the residual they cannot read

December 10, 2026, overnight checkpoint 2. This is an **unconditional** bound for the signed quaternion prime row, independent of Dirichlet GRH. Its scale is \(X\exp(-c\sqrt{\log X})\), not \(X^{1/2+\epsilon}\). It quantifies a failure of the rational progression substitute: even moduli growing subexponentially cannot remove more than an exponentially small fraction of the signed row's least-squares energy. The real-exceptional-zero issue is resolved for these **twists near 1**, not for potential real zeros elsewhere in the critical strip.

Let \(\rho=\operatorname{Ind}_{F}^{\mathbb Q}\xi\) be an irreducible degree-two Artin representation induced from a finite-order character over a fixed quadratic field \(F\), so \(\xi^\sigma\ne\xi\) for its nontrivial automorphism. Write \(\theta(p)=\operatorname{tr}\rho(\mathrm{Frob}_p)\) at unramified rational primes. This includes the [quaternion packet](grh_quaternion_prime_packets_exact_square_budget_and_abelian_correction_20261210.md) and the standard character of the [\(S_3\) cubic \(x^3-x-1\)](grh_overnight_deficit_only_nonabelian_handoff_20261209.md).

For every fixed \(A>0\), there is an effective \(c_A>0\), depending also on the fixed representation, such that uniformly for Dirichlet characters \(\chi\bmod q\) with \(q\le\exp(A\sqrt{\log X})\),
\[
\sum_{\substack{p\le X\\ p\ {\rm unramified}}}
  \theta(p)\chi(p)(1-p/X)\log p
 \ll_A X \exp(-c_A\sqrt{\log X}).
\]
The same absolute bound holds with \(\chi(p)\) replaced by any one reduced residue-class indicator mod \(q\).

## Conjugate real inducing twists exclude a Siegel term

Let \(\chi_F\) be the pullback by the norm to \(F\) of the primitive inducing Dirichlet character. It is invariant under \(\sigma\); its finite conductor divides \(q\mathcal O_F\). The primitive Hecke character of the twist is \(\eta=\xi\chi_F\), with \(\eta^\sigma\ne\eta\), and both have analytic conductor \(O_\rho((q+1)^2)\) at bounded height. Since conjugation permutes the ideals with unchanged norm, \(L_F(s,\eta^\sigma)=L_F(s,\eta)\), including their finite primitive Euler factors.

Use the [classical Hecke zero-free region](https://academic.oup.com/imrn/article/2018/16/4991/3063835) with its only possible exceptional zero real and simple, belonging to a real character. If \(\eta\) is nonreal, there is no exception. If \(\eta\) is real, both \(\eta,\eta^\sigma\) are distinct nontrivial quadratic characters. Their fixed extensions give a biquadratic extension \(E/F\) with
\[
\zeta_E(s)=\zeta_F(s)L_F(s,\eta)L_F(s,\eta^\sigma)L_F(s,\eta\eta^\sigma).
\]
The absolute discriminant of \(E\) is \(O_\rho((q+1)^6)\), by conductor-discriminant and the product character conductor dividing the common conductor modulus of the two (which itself divides a fixed ideal times \(q\mathcal O_F\)). Any real zero sufficiently close to 1 of the common Hecke function would be a double zero of \(\zeta_E\), since no other factor has a pole there. This is excluded by the [Dedekind zero-free theorem with a simple real exception](https://arxiv.org/abs/1106.1868), shrinking the effective constant against \(\log(q+3)\) as necessary. Thus, in both cases, \(L_F(s,\eta)\) is zero free throughout
\[
\Re s\ \ge\ 1-\frac{c_\rho}{\log((q+3)(|t|+3))}
\]
for an effective \(c_\rho>0\). This argument does not assume the conductor remains bounded and does not assert that all real critical-strip zeros are impossible.

## Integrated contour bound

The full ideal ramp for \(\eta\) is the inverse Mellin integral of \(-L_F'/L_F(s,\eta)\,X^s/[s(s+1)]\). Take height \(T=\exp(\sqrt{\log X})\) and move to \(1-\delta\), with \(\delta=c_\rho/[2\log((q+3)(T+4))]\) (decrease \(c_\rho\) to keep the strip above \(3/4\)). In this rectangle the nearby-zero expression for \(L'/L\) and the unit-height zero count give the bound \(O_\rho(\log^2((q+3)(T+4)))\): each nearby zero is at horizontal distance at least \(\delta\), and there are \(O_\rho(\log((q+3)(T+4)))\) of them. This expression follows from the completed Hecke function's logarithmic derivative by comparing with \(2+it\), where the Euler series is absolutely convergent. The kernel decays quadratically, so the vertical term is \(O_\rho(X^{1-\delta}\log^2((q+3)(T+4)))\). The two horizontal terms are \(O_\rho(X\log^2((q+3)(T+4))/T^2)\); the original line's truncated tails are \(O_\rho(X\log^2 X/T)\) by absolute convergence on \(1+1/\log X\). There is no main pole to cross because the inducing character is nontrivial. Absorb the logarithms by decreasing \(c_A\).

At rational primes away from the finitely ramified places and \(q\), the degree-one Hecke prime terms give exactly \(\theta(p)\chi(p)\) by induction; rational inert primes have no norm-\(p\) term and trace zero. Terms of norm \(p^j,\ j\ge2\), altogether cost \(O_\rho(\sqrt X\log^2 X)\); primes removed at \(q\) cost at most \(O_\rho((1+\log q)\log X)\). Neither affects the displayed bound. Orthogonality gives the indicated progression estimate by averaging, not summing, over characters.

## Consequence: no growing rational residue table can absorb the row

For Dedekind's fixed quaternion field, put \(u_p=\theta(p)/2\), and omit primes dividing \(q\) or the field discriminant. Give each prime the nonnegative weight \(w_p=(1-p/X)\log p\). Among *all* real predictors \(b(p\bmod q)\) (even chosen after seeing every prime up to \(X\)), the minimum squared weighted error is
\[
\sum_p w_p u_p^2-\sum_{\substack{a\bmod q\\(a,q)=1:N_a>0}}\frac{S_a^2}{N_a},
\quad N_a=\sum_{p\equiv a}w_p,\quad S_a=\sum_{p\equiv a}w_pu_p .
\]
Since \(|u_p|\le1\), each potential improvement \(S_a^2/N_a\) is at most \(|S_a|\). Choose \(a_\rho>0\) smaller than \(c_1/2\). The progression bound implies **uniformly for \(q\le\exp(a_\rho\sqrt{\log X})\)** that the total improvement is \(O_\rho(X e^{-c_1\sqrt{\log X}/2})\), including cells with very few primes. No lower bound on individual unsigned cells or exceptional-zero assumption about their Dirichlet functions is needed.

Here \(u_p^2=1\) precisely in the fixed split classes \(1,23\bmod24\), and is zero elsewhere at unramified primes. The fixed-progression PNT and the ramp factor give \(\sum w_pu_p^2=X/8+o(X)\), uniformly after deleting primes dividing \(q\) since their log weights sum to \(O(\log q)\). Thus the least residual is \(X/8+o(X)\). This strengthens the two-prime obstruction from the first checkpoint to a full uniform projection obstruction. It does **not** rule out cancellation inside the residual over long additive intervals or settle the critical-scale signed mean. That is the next analytic target rather than another rational congruence table.
