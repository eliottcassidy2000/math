# The remaining norm of a random fixed-size adjacent-square mask

2026-12-12. [Lagrange's transfer phase](lagrange_discrete_square_mask_largest_norm_placement_20261212.md) orders the extreme placements of adjacent-square deletions. It also gives a **Gaussian fluctuation law** for the typical placement, on a different scale than the deterministic gap between the extreme arrangements.

Let \(m=n/2\) be the number of projective slots, and choose a uniform \(h\)-subset of the \(m\) cyclic comparisons to delete, with \(h/m\to\rho\in(0,1)\). Let \(\Lambda\) be the remaining operator norm in the original unnormalized \(n\)-vertex field. Put \(a=\pi/2\), \(r=m-h\), and
\[
b_{m,h}=\frac{2m}{a}-\frac{2a}{3m^2}
 \left(13m-12r-\frac{6h r}{m-1}\right).
\]
Then
\[
m^{3/2}(\Lambda-b_{m,h})
\ \Longrightarrow\ {\cal N}\!\left(0,\,[2\pi\rho(1-\rho)]^2\right).
\]
The theorem is for uniformly sampled fixed-size adjacent-square masks, not ordinary random tournaments or arbitrary missing graphs.

**A run count gives the complete leading fluctuation.** Let \(J\) count maximal deleted runs on the cycle. The number of isolated slots in the erased-edge graph is \(N_1=r-J\) (each maximal retained run of length \(b\) contributes \(b-1\) isolated slots). Thus Lagrange's phase coefficient is \(C_3=13m-18r+6N_1=13m-12r-6J\). Solving the first-zero condition at \(a/m\), using the uniform remainder and \(C_3,C_5=O(m)\), gives
\[
\Lambda=\frac{2m}{a}-\frac{2a}{3m^2}(13m-12r-6J)+O(m^{-3}),
\]
uniformly in the mask. For example the pole-location change is \(C_3a^3/(3m^4)+O(m^{-5})\) before taking \(2/u\). The mask-dependent fifth phase term therefore vanishes on the \(m^{-3/2}\) fluctuation scale.

**The cyclic count is a size-biased hypergeometric.** For \(j\ge1\), marking a run start and taking the two positive length compositions gives
\[
\Pr(J=j)=\frac{m}{j}\,
 \frac{\binom{h-1}{j-1}\binom{r-1}{j-1}}{\binom m h}
=\frac{mj}{hr}\frac{\binom h j\binom r j}{\binom m h}.
\]
Indeed each cyclic labeled placement with \(j\) runs is counted \(j\) times by the marked-start enumeration. The last two binomial factors are the law of \(X\), the number of marked objects in a sample of \(h\) drawn without replacement from \(m\) objects of which \(r\) are marked. Hence \(J\) is \(X\) size-biased, where \(\mu=\mathbb E X=hr/m\) and \(\sigma^2=\operatorname{Var}X=h^2r^2/[m^2(m-1)]\). Their total variation distance is at most \(\sigma/(2\mu)=1/(2\sqrt{m-1})\), and \(\mathbb E J=\mu+\sigma^2/\mu=hr/(m-1)\).

For completeness, the hypergeometric normal limit in this range follows directly by Stirling's formula on \(\binom h j\binom r j/\binom m h\): uniformly for bounded \(|j-\mu|/\sigma\), the two binomial entropy expansions have canceling linear terms, quadratic term \(-(j-\mu)^2/(2\sigma^2)\), and cubic error \(O(m^{-1/2})\). The factorial prefactor is \((1+o(1))/(\sqrt{2\pi}\sigma)\); Chebyshev controls the discarded tails. The total variation estimate gives the same limit for \(J\), and its mean shift from \(\mu\) is \(O(1)\). Substituting \(\Lambda-b_{m,h}=4a(J-\mathbb EJ)/m^2+O(m^{-3})\) gives the stated law.

The March seam, June baseline/defect, and September exact-boundary archive draws carry through this same adjacent-mask session. The useful exact map here is not from a scalar spectral moment to a Hamilton count: it is from a cyclic deletion word to its run count, which captures the first random fluctuation of the real norm.
