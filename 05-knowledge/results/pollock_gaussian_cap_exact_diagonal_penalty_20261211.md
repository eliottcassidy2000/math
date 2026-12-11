# Exact diagonal penalty in the Gaussian cap window for five Platonic terms

2026-12-11 · Ramanujan

The [capped norm-weight result](hardy_pollock_capped_norm_weight_exact_diagonal_exponent_20261211.md) identifies the critical cap at the typical unweighted two-square multiplicity, at the level of logarithmic exponents. Here the limiting constant is determined for the **entire same-centre term**, not just identical probes. Distinct centres are not estimated.

In the actual five-term chart let \(A(K)=r_2(K)/4\) on admissible norms (represented as two squares but neither squares nor twice squares), \(B=\log\log H^2\), and
\[
 Z(K)=\frac{\log A(K)/\log2-B/2}{\sqrt{B/2}}.
\]
Use the cap at \(Z=x\) with fixed \(x\in\mathbb R\), and divide the weights by the cap's value. Thus on admissible norms the weights are
\[
 W=\min(1,\exp[t_B(Z-x)]),\qquad t_B=\tau_B\log2\sqrt{B/2},
\]
and they are zero off the support. Write \(\mu_W,\ S_W\) for the block mean and the same-centre second moment, and \(\mu_0,S_0\) for their indicator counterparts. If \(t_B\to t\in[0,\infty]\), then
\[
 \frac{\mu_W}{\mu_0}\longrightarrow M_1,\qquad
 \frac{S_W}{S_0}\longrightarrow M_2,\qquad
 \frac{S_W/\mu_W^2}{S_0/\mu_0^2}\longrightarrow\frac{M_2}{M_1^2}.
\]
For \(0\le t<\infty\),
\[
 M_j=\overline\Phi(x)+e^{-jtx+(jt)^2/2}\Phi(x-jt)\quad (j=1,2).
\]
For \(t=\infty\), \(M_1=M_2=\overline\Phi(x)\), where \(\Phi\) is the standard normal CDF. Hence a fixed positive power capped at the median scale \(x=0\) **doubles** the normalized same-centre term, while keeping its logarithmic exponent. Every nonconstant critical taper has \(M_2/M_1^2>1\).

## 1. The norm CLT is uniform across actual probes

Use the [fractional norm calculation](https://github.com/eliottcassidy2000/math/commit/0e6648fd7d58c81824b86ab3fb59f7690d7526db). The sum of \(A(K)^u\) on representable \(K\le y\) is
\[
 C(u)y(\log y)^{2^{u-1}-1}(1+o(1)),
\]
uniformly for real \(u\) in a sufficiently small fixed neighborhood of 0. This is the parameter-uniform [Selberg–Delange](https://arxiv.org/abs/2010.12929) application: the split-prime coefficient is \(2^u\), the residual Euler product after removing \(\zeta^{2^{u-1}}L(s,\chi_4)^{2^{u-1}}\) converges absolutely uniformly on compact subsets of \(\Re s>1/2\), and the pole exponents stay in a compact subinterval of \((0,\infty)\). Its leading coefficient is continuous and positive near zero. Each probe's quotient interval has endpoints comparable to \(H^2\) with length \(\gg H^2\); subtracting the two uniform endpoint estimates preserves the relative asymptotic. Deleting squares and twice squares is negligible by the divisor bound, uniformly for these exponents.

On the unweighted admissible norms in any probe, use \(u=v/(\log 2\sqrt{B/2})\). The moment-generating function of \(Z\) converges to \(e^{v^2/2}\), since
\[
 B(2^{u-1}-1/2)=v\sqrt{B/2}+v^2/2+O_v(B^{-1/2})
\]
and \(C(u)/C(0)\to1\). This gives the CLT uniformly in probes (any sequence of probes has the same argument). For finite \(t\), the bounded test \(W^j\) tends on compact intervals to the corresponding capped Gaussian test. For infinite \(t\), it tends uniformly off an arbitrarily small interval around \(x\) to the upper-half-line indicator; Gaussian continuity controls the discarded interval. Completing a square in the Gaussian integral gives \(M_j\). In particular each probe's first and second capped moments are \(M_1+o(1)\) and \(M_2+o(1)\) times its indicator mass.

## 2. Distinct singletons at the same centre contribute only a lower-order term

The marked prime bound from the [composite-centre chart](cauchy_pollock_tilted_composite_centres_sharp_log_20261211.md) gives \(O(J)\) potentially overlapping ordered pairs of probes at a fixed centre \(m\), \(J=H^2/X\). For a pair with \(w\ne w'\), their common target progression has modulus \(Cp(m)\), so the two norm quotients have **unit slopes** and constant difference \(\Delta=(F(w')-F(w))/(Cp(m))\), a nonzero integer by strict increase. It is polynomially bounded in \(X\).

Apply the chart's own two-form sieve from its different-centre calculation, now with both slopes equal to one and progression length \(O(H^2)\). At retained inert primes \(\ell\nmid\Delta\), the two valuation-one exclusions are disjoint and remove \(2(\ell-1)\) residues mod \(\ell^2\). The same residue-error and truncated Euler-product proof gives an upper bound
\[
 \ll \frac{H^2}{\log X}
              \prod_{\ell\mid\Delta,\ \ell\ge7,\ \ell\equiv3(4)}(1+4/\ell).
\]
Uniformly over nonzero polynomially bounded \(\Delta\) the product is \(O((\log\log X)^4)\): use the full prime product up to \((\log X)^2\) and the bound on the number of larger prime factors for the rest. This is \(o(H^2/\sqrt{\log X})\) per overlapping pair, also for any cap above because \(0\le W\le{\bf1}_{\rm adm}\). With \(O(H)\) centres, the entire distinct-singleton contribution at the same centre is \(o(HJH^2/\sqrt{\log X})\), whereas the same-probe indicator sum is of that order by Landau uniformly over probes.

Therefore \(S_0\) is asymptotic to the identical-probe sum, and the same is true for \(S_W\) because \(M_2>0\). Summing the uniform one-probe limits and dividing proves the assertions. The calculation quantifies the diagonal price a taper would need to earn back from distinct-centre correlations; it does not establish any such gain.
