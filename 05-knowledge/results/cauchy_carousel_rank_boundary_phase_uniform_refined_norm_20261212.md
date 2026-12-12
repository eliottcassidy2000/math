# Refined carousel norm at the mod-three rank boundary

2026-12-12. [Shannon's three-phase correction](shannon_carousel_rare_rank_three_phase_boundary_20261212.md) is necessary for the *mass* of an extreme rank event. For the *conditional refined norm* the three phases do not split the limiting Gaussian, provided the number of exceptional deleted runs is \(o(\sqrt j)\). In particular this covers the extremal rank event in every feasible residue phase of the deletion budget.

Let \(m\) be the number of projective slots, \(h\) the number of erased adjacent squares, \(j\) the number of deleted runs, and \(b=o(\sqrt j)\) the number of runs whose lengths are not \(1\bmod3\). Assume \(j/m\to\gamma>0\), \(h/j\to\mu>1\), and condition on a feasible triple \(h,j,b\). Let \(\Lambda_*\) be the fifth-phase center of the [interior refined norm law](cauchy_carousel_fixed_rare_rank_refined_norm_clt_20261212.md), except that the weighted count of short deleted runs is centered at
\[
 \frac{80j}{1+(h-j)/(3j)} .
\]
Put \(z=(\mu-1)/(\mu+2)\). Then
\[
 m^{7/2}(\Lambda-\Lambda_*)\ \Longrightarrow\
 {\cal N}\!\left(0,16\pi^6\gamma\,z^2(1-z)\right).
\]
In particular neither the existence of one forced exceptional run nor the residue phase of the target produces a second limiting norm law.

After marking a run start, the deleted lengths are an ordered composition. Relabel the \(b\) exceptional slots first when reading symmetric statistics. The ordinary lengths are \(1+3G_i\), and the exceptional lengths are \(2+U_i+3G_i\), \(U_i\in\{0,1\}\). Conditional on the whole Bernoulli digit pattern, the \(j\) nonnegative \(G_i\) are uniformly distributed on
\[
 \sum_iG_i=M=\frac{h-j-b-\sum U_i}{3},
\]
whenever this is integral. The phase restriction acts only on the admissible exceptional pattern. For all feasible patterns, \(M/j\to(\mu-1)/3\), and \(M-(h-j)/3=O(b)=o(\sqrt j)\) uniformly.

The fifth-phase random score \(80N_2+10N_3\), with \(N_2,N_3\) counting deleted runs of lengths one and two, differs from \(80\sum_i1_{\{G_i=0\}}\) by at most \(80b\). Represent the uniform nonnegative composition by independent geometrics of continuation \(M/(M+j)\), conditioned on their sum being \(M\). The conditional Fourier argument for one geometric type (now in the \(G\)-coordinate, of span one) gives a CLT for the number of zeros. Its residual variance per slot tends to
\[
 \operatorname{Var}(1_{\{G=0\}})-
 \frac{\operatorname{Cov}(1_{\{G=0\}},G)^2}{\operatorname{Var}G}
 =(1-z)z-z(1-z)^2=z^2(1-z).
\]
The Fourier estimates are uniform over the feasible patterns because \(M/j\) stays in a compact positive interval. Their respective centers \(j/(1+M/j)\) differ from the displayed common zero-count center by \(O(b)=o(\sqrt j)\). Consequently any mixture over the feasible exceptional patterns gives the same limiting Gaussian; no one-saddle approximation is needed to normalize the rank probability. Finally apply the fifth-phase response coefficient \(\pi^3/(20m^4)\) and multiply the zero count by 80.

This is the adjacent-square boundary ensemble, not an unrestricted sign-palette result. The archive's marked carry lesson is used by first taking the correct residue-conditioned digit pattern and only then projecting to the real score.
