# A signed Pascal pole selector: exact escape and separate Artin holomorphy

**Proved:** polynomial marking prevents cancellation in the exact Pascal escape-rate theorem for signed divisors, and a square-corrected first-prime row separates line confinement from nonnegative orders. No actual prime row bound or GRH proof is deduced. This extends the [positive-order Pascal escape](../grh_split_prime_pascal_escape_20261209.md), the [Klein marker for signed poles](../klein_late_prime_dedekind_marker_20261208.md), and the [ordered/unordered square correction](SQUARE-ORBIT-PASCAL.md).

## 1. Marking one pole costs only a bounded number of row orders

Let \(F(z)=\sum_{j\ge0}c_jz^j\) be analytic near zero and meromorphic off the slit \([1,\infty)\), with simple poles (of arbitrary signed or complex residues), whose reciprocal addresses \(t_i\) accumulate only at zero. Define \(\mathcal L(t^j)=c_j\), so the weighted row is \(\mathcal L(b_{N,m})\) with \(b_{N,m}(t)=\binom Nm t^m(1-t)^{N-m}\). Write \(V_N=\sum_m|\mathcal L(b_{N,m})|\), and \(\mathcal L_M(p)=\mathcal L(Mp)\) for any fixed polynomial \(M(t)=\sum_j a_jt^j\). The exact Bernstein identity
\[
 t^j b_{N,m}(t)=\frac{\binom Nm}{\binom{N+j}{m+j}}\,b_{N+j,m+j}(t)
\]
gives \(V_N(\mathcal L_M)\le \sum_j|a_j|V_{N+j}(\mathcal L)\). The binomial ratio is at most one. Thus fixed polynomial marking cannot increase the limsup exponential escape rate.

If there is an off-slit pole, let \(S_*=\max_i(|t_i|+|1-t_i|)>1\). On the large inverse-\(t\) circle the row is an integral with kernel \(F(1/t)b_{N,m}(t)/t\); for the marked row multiply this by \(M(t)\). Deform to a thin stadium about \([0,1]\) with \(|t|+|1-t|<S_*\) on its boundary and avoiding all poles. The integral over it costs \(O_{F,M}(R^N)\) in row norm for \(R<S_*\). There are finitely many poles outside; choose \(M\) to vanish at every one except a selected maximizer \(t_*\). Its single nonzero vector is a fixed scalar times \((b_{N,m}(t_*))_m\), with exact norm a nonzero constant times \(S_*^N\). The triangle and reverse triangle inequalities prove the exact marked rate \(S_*\). The finite-shift bound gives the unmarked lower rate, and the original stadium with all its residues gives the upper rate. Unlike a single ray, this proof makes no noncancellation assumption on residues or conjugate phases. If no pole lies off the slit, progressively thinner stadiums give \(\limsup V_N^{1/N}\le1\).

## 2. A real Artin row and its signed spectral correction

Fix an actual real-valued character \(\chi\) of a finite Galois group over \(\mathbf Q\), not assuming Artin holomorphy. Let \(m=\langle\chi,1\rangle\) and write \(\Xi_\chi(s)=(s(s-1))^m\Lambda_\chi(s)\) for the completion after removing the known poles. Its signed orders are those of the nontrivial divisor, with the usual functional equation and zero/pole counting given by a fixed Brauer list of finite-order Hecke factors. Define
\[
 w=\sqrt{a(1-z)},\quad s=1/2+w,\quad a=9/4,\qquad
 F_\chi(z)=\frac a{2w}\left(\frac{m}{s-1}
          -\sum_p \operatorname{tr}(\mathrm{Frob}_p|\rho^{I_p})\log p\,p^{-s}\right),\qquad
 \Phi_\chi=\frac a{2w}\frac{\Xi'_\chi}{\Xi_\chi}(s).
\]
Use the usual ramified Frobenius trace on inertia invariants. We may replace its prime sum row by a cutoff \(Y_N\ge16^N\), at exponentially small total row error \(O_\chi((1+N)(7/16^{5/7})^N)\), by the Cauchy estimate on \(|z|=1/3\) in the [first-prime note](../grh_split_prime_pascal_escape_20261209.md). No conductor or archimedean data enter \(F_\chi\).

The square character is \(\psi^2\chi(g)=\chi(g^2)\), the virtual representation \(\mathrm{Sym}^2\rho-\wedge^2\rho\). Its trivial multiplicity is the Frobenius–Schur indicator for an irreducible \(\chi\), so it can be \(+1\) or \(-1\) here. Use this square character at \(v=2s\) by a fixed Brauer expansion; all its Hecke factors are nonzero on \(\Re v=1\) apart from the known trivial pole. The Euler mismatch from \(k\ge3\) and ramified primes is bounded on \(\Re s\ge1/2\) just as in the [permutation version](SQUARE-ORBIT-PASCAL.md). The same right-semicircle argument, with the [Hecke zero-free region](https://msp.org/ant/2019/13-5/ant-v13-n5-s.pdf#page=59), gives the exact identity
\[
 F_\chi(z)-\Phi_\chi(z)
   =\frac{\langle\psi^2\chi,1\rangle}{4(1-z)}
      +\int_{[0,1]} \frac{d\mu_{\chi,\rm ac}(t)}{1-tz},
 \tag{1}
\]
where \(\mu_{\chi,\rm ac}\) is a fixed absolutely continuous signed measure of finite variation. It is computed from the regularized square-character log derivative on \(\Re v=1\), the known gamma/discriminant terms, \(-m/s\), and the absolutely convergent Euler mismatch. Explicitly it is the pushforward by \(t=a/(a+u^2)\) of \(a\Re H(iu)\,du/(\pi(a+u^2))\) with
\[
 H(w)=\sum_{p,k\ge2}\frac{\operatorname{tr}(\mathrm{Frob}_p^k|\rho^{I_p})\log p}{p^{ks}}
          -\frac{\langle\psi^2\chi,1\rangle}{2s-1}
          -\frac{m}{s}-\frac12\log q_\chi-\frac{\Gamma'_\chi}{\Gamma_\chi}(s)
\]
continued first using the companion at \(2s\). No claim of effective small field dependence in this general Brauer version is needed.

## 3. Two independent decision conditions

**Line confinement** of the entire nontrivial *signed divisor* is equivalent to uniform boundedness of total first-prime row variation, and also to a limsup exponential rate at most one. Indeed (1) changes row variation by \(O_\chi(1)\) and leaves off-slit poles intact. A signed divisor away from the line gives an off-slit pole of the log derivative; the signed selector gives its exact escape rate \(\max_{\rho,\ \Re\rho>1/2}(|t_\rho|+|1-t_\rho|)\), where \(t_\rho=a/(a-(\rho-1/2)^2)\). Reflection is used to reduce to the right half-plane. Conversely, under confinement the order-one Hadamard formula, applied by Brauer induction and paired under \(s\leftrightarrow1-s\), makes \(\Phi_\chi\) the Stieltjes germ of a finite **signed atomic** measure \(\mu_{\rm div}\). A pair at ordinates \(\pm\gamma\) contributes weight \(\operatorname{ord}_{1/2+i\gamma}(\Xi_\chi)t(\gamma)\); the central weight is half its central order. Absolute summability follows from the zero/pole bound for the fixed Brauer list. All the row norms are then bounded by the sum of the finite variation costs.

**Nonnegative orders once confined** can be separated from the known continuous background without a zero table. Subtract just the endpoint atom in (1), by changing the last cell \(m=N\) by the known scalar. Do not subtract all of the background pointwise. The limit of the sum of negative parts of the resulting signed cells is exactly
\[
   \mu_{\chi,\rm ac}^-([0,1])+\mu_{\rm div}^-([0,1]).
 \tag{2}
\]
This uses the [Bernstein variation limit](../grh_overnight_prime_truncation_tv_20261209/README.md), preservation of the signed total mass by the binomial row, and mutual singularity of the continuous and atomic measures. In particular equality to the **known** continuous negative mass is equivalent to nonnegative nontrivial signed orders. For a quaternionic character the false central atom is negative; if it is not removed it can contaminate even the sign of the endpoint. The proposed tests therefore separate two problems usually lost in unsigned counting: no off-line orders, and no negative on-line orders. This is a criterion for GRH and the nontrivial Artin pole problem, not a claim either test passes.

The remaining work is a direct bound on the arithmetic row and a direct comparison of its limiting negativity with the continuous background. An exact finite polynomial marking makes the criterion robust under cancellations; it does not itself produce such an arithmetic bound.
