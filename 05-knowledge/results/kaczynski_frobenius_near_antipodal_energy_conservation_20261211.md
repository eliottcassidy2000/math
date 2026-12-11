# A thin quadratic lane leaves the full near-antipodal energy unchanged

The exact slope guard has a simple global consequence when one averages over the deep sum of two equal-exponent principal charts. An entire quadratic lane can appear or disappear without changing the total pair energy. The reason is an exact replacement of a conditional geometric distribution, not a cancellation of signs.

Let p be odd, s≥1, and take two local unit-power graphs f,h with the same exponent γ, where γ and γ−1 are units. The two input centers u_0,v_0 are opposite modulo p^s, so their deep sums run uniformly through p^s Z_p. Assume the slopes agree at the two centers modulo p^s. Observe the deep sum \(S\) at precision at least the shallow output precision \(r\); for each S observe \(g_S(t)=f(u_0+t)+h(S-u_0-t)\) modulo p^r with t uniformly in p^s Z_p. This formulation is equally valid on finite residue rings at enough precision. Set B=max(0,r−2s).

Since \(h'\) has unit derivative on its disc, the equation \(h'(v_*)=f'(u_0)\) determines a unique v_* in that disc, and
\[
 v_p(g'_S(0))=v_p(S-S_*),\qquad S_*=u_0+v_*.
\]
Let c_*=v_p(S_*) if S_*≠0. From [the exact deep-sum guard](kaczynski_frobenius_near_antipodal_deep_sum_slope_guard_20261211.md), the shallow read is quadratic exactly on the thin lane
\[
             S\equiv S_* \pmod{p^{s+c_*}} .
\]
Indeed v_p(S−S_*)≥s+v_p(S) implies v_p(S)=c_* (because s≥1), so the guard reduces to that single congruence. Its fraction in p^s Z_p is p^(-c_*). If S_*=0 there is no quadratic lane for nonzero S; at S=0 the constant case agrees with the uniform-read model at its maximum valuation.

## Exact energy conservation and higher-order correction

Define collision energy conditionally on the exact deep sum: sample two independent uniform t at that S and ask whether their shallow outputs agree. Average this over S. For every S_*, the answer is exactly
\[
 \boxed{\ p^{-B}\big(1+B(1-1/p)\big).\ }
\]
To see this, first use the uniform-read surrogate at every S. With \(J=v_p((S-S_*)/p^s)\), the isometry offset is s+J, so its shallow collision probability is \(p^{-\max(0,B-J)}\). The valuation J has geometric law \(\Pr(J\ge j)=p^{-j}\), independently of S_*. Summing gives the boxed answer. On the lane J≥c_* the remaining J−c_* has the same geometric law. Thus the conditional surrogate energy there is the antipodal linear mixture's energy at depth \(B'=\max(0,B-c_*)\). The actual read on the lane is the quadratic model at precisely depth B', which has the same energy. Replacing one by the other leaves the average unchanged.

The same replacement calculation applies to any function of the relative fiber size sampled by an input. Outside the lane nothing changes; inside, replace the antipodal histogram at depth B' by the quadratic histogram at that depth. In particular, compared to the exactly antipodal case S_*=0, the change in an average representation moment of order m is \(p^{-c_*}\) times the difference of the corresponding two conditional moments at depth B'. It vanishes identically for the pair-energy moment, and is strictly negative for integer m≥3 if B'>0 by [the convex-order calculation](kaczynski_frobenius_equal_energy_convex_entropy_crossover_20261211.md). The conditional Shannon entropy averaged over S drops by exactly \(p^{-c_*}\) times the explicit conditional entropy gap there, which approaches one bit at large B'. Since the deep output is itself retained and uniformly distributed, adding its entropy gives the same difference for the joint Shannon entropy. If B≤c_* even these higher readouts do not distinguish the lane at that shallow precision.

Thus the comparison is not just equal energies at two endpoints: there is an entire ramified interpolation with a quantified thin-lane difference invisible to second moments.
