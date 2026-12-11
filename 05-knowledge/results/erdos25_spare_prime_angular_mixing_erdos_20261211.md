# Erdős #25: spare prime factors restore the angular Haar width

**Proved, restricted harmonic comparison and density criterion.** On a gcd type, prime coordinates unused by the current multiples test can randomize the unit residue without changing membership in that test. This gives a charge proportional to the *actual* angular Haar width when the reduced modulus is small and enough prime coordinates are free. It can beat the logarithmic gain from [short multiplier packing](erdos25_angular_multiplier_packing_erdos_20261211.md) by a power. The unrestricted [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25) remains open.

## 1. An independent unit factor after freezing one gcd type

Let \(M=M(D)\) be the multiples union of a set of positive integers \(D\), and \(F\) the set of primes occurring in \(D\). Let \(R\) be periodic modulo \(Q\). On \(O_d=\{\gcd(n,Q)=d\}\), \(q=Q/d\), write \(S_d\) for the permitted unit residues of \(n/d\bmod q\) and \(\lambda_d=|S_d|/\varphi(q)\). Use the trivial group when \(q=1\).

Work with the Dirichlet probability \(\mathbb P_s(N=n)=n^{-s}/\zeta(s)\), \(s>1\). Prime valuations are independent with geometric tails \(p^{-sk}\). Conditional on \(O_d\), coordinates at \(p\mid q\) are fixed, and those at \(p\mid d\) with \(p\nmid q\) have independent geometric excess above the fixed power in \(d\). Thus after division by \(d\), the coordinates at **all** \(p\nmid q\) again have the usual independent geometric law. Those with \(p\notin F\) do not influence \(M\), even if they were constrained below by a saturated power of a prime in \(Q\).

More generally choose any spare set \(\mathcal L\subseteq\{p:p\nmid q,\ p\notin F\}\). Let \(\nu\) be the law modulo \(q\) of \(\prod_{p\in\mathcal L}p^{E_p}\), with independent \(\mathbb P(E_p\ge k)=p^{-sk}\). Fix all other coordinates after conditioning on \(O_d\). The event \(M\) is then already decided, and the residual unit angle is a fixed unit times the independent factor with law \(\nu\). In particular
\[
\mathbb P_s(M\cap R\cap O_d)
 \le \sigma_s(S_d,\nu)\,\mathbb P_s(M\cap O_d),\qquad
 \sigma_s(S,\nu)=\max_{u\in(\mathbb Z/q)^\times}\nu(uS).
 \tag{1}
\]
Finite prime approximations suffice, or use almost-sure finiteness of the geometric product since \(\sum_p p^{-s}<\infty\).

For a character \(\chi\) of the unit group, its Fourier coefficient is
\[
 \widehat\nu(\chi)=
 \prod_{p\in\mathcal L}\frac{1-p^{-s}}{1-\chi(p)p^{-s}}.
\]
In particular
\[
 |\widehat\nu(\chi)|
 \le \exp\!\left[-\frac49\sum_{p\in\mathcal L}
        (1-\Re\chi(p))p^{-s}\right].
 \tag{2}
\]
Writing \(x=p^{-s}\), the negative log of the single coefficient is \(\frac12\log(1+2x(1-\Re\chi)/(1-x)^2)\), at least \(x(1-\Re\chi)/(1+x)^2\). Thus a prime carrying the trivial value of \(\chi\) contributes no mixing in that direction. Fourier inversion gives the absolute bound
\[
 \sigma_s(S,\nu)\le
 \lambda+\min\left\{\lambda\sum_{\chi\ne1}|\widehat\nu(\chi)|,\
 \sqrt{\lambda(1-\lambda)}
       \left(\sum_{\chi\ne1}|\widehat\nu(\chi)|^2\right)^{1/2}\right\};
 \tag{3}
\]
one may cap the expression at one. These are just the coefficient bound \(|\widehat{1_S}|\le\lambda\) and Parseval, respectively.

## 2. An elementary relative estimate with all spare primes

Use every spare prime outside \(F\) and \(q\). Put \(T_F(q,s)=\sum_{p\in F,\ p\nmid q}p^{-s}\). For every nonprincipal character,
\[
|\widehat\nu(\chi)|
 \le \frac{|L(s,\chi)|}{L(s,\chi_0)}\exp(3T_F(q,s)).
 \tag{4}
\]
This is the closed Euler product with the \(F\)-factors removed; the removed factors have absolute cost at most \((1+x)/(1-x)\le e^{3x}\), for \(0\le x\le1/2\).

No zero-free region or prime-distribution theorem is needed to bound the sum of the \(L\)-values here. For \(1\le r\le q\) let \(A_r(s)=\sum_{n\equiv r\bmod q}n^{-s}\), with positive integers in the sum. The terms beyond the first lie between \(q^{-s}(\zeta(s)-1)\) and \(q^{-s}\zeta(s)\), so
\[
 |A_r(s)-q^{-s}\zeta(s)|\le r^{-s}.
\]
Character orthogonality over the unit residues implies
\[
 \sum_{\chi\ne1}|L(s,\chi)|^2
 \le\varphi(q)\sum_{(r,q)=1}|A_r(s)-q^{-s}\zeta(s)|^2
 \le 2\varphi(q).
\]
Hence \(\sum_{\chi\ne1}|L(s,\chi)|\le\sqrt2\,\varphi(q)\). Also \(L(s,\chi_0)=\zeta(s)\prod_{p\mid q}(1-p^{-s})\ge\varphi(q)/(q(s-1))\). Combining (3)–(4) gives
\[
 \sigma_s(S_d,\nu)
 \le \min\big\{1,\lambda_d(1+\sqrt2\,q(s-1)e^{3T_F(q,s)})\big\}.
 \tag{5}
\]

Use \(s=1+1/\log Y\), for \(Y\ge2\). The [gcd-type Dirichlet comparison](erdos25_settled_gcd_orbit_harmonic_bound_erdos_20261211.md) still bounds \(\mathbb P_s(M\cap O_d)\) by \(e^{\Lambda(Q)/\log Y}\mu(M\cap O_d)\), where \(\Lambda(Q)=\sum_{p\mid Q}\log p/(p-1)\). Thus, with either the exact \(\sigma_d\) in (1) or its bound (5),
\[
 H_{M\cap R}(Y)\le
 e(1+\log Y)e^{\Lambda(Q)/\log Y}\sum_{d\mid Q}\sigma_d\,\mu(M\cap O_d).
 \tag{6}
\]
This uses \(n^{-1}\le e n^{-s}\) up to \(Y\). Haar unit-invariance makes the **true** width on type \(d\) equal to \(\lambda_d\mu(M\cap O_d)\). For example, if \(q\le(\log Y)^{1-\eta}\) and \(T_F(q,s)\le(\eta/6)\log\log Y\), the relative error in (5) is \(O((\log Y)^{-\eta/2})\). A huge \(Q\) is compatible with this requirement on a type with large \(d\); only the remaining unit modulus \(q\) enters (5).

## 3. How this changes the virtual-owner criterion

In the [interlaced virtual-owner theorem](erdos25_interlaced_virtual_first_stage_erdos_20261211.md), an earlier guard \(V_{j,X}\subseteq U_{<j,X}\) may have any period dividing the earlier truncated lcm. Use its translated complement as \(R\); there is **no** requirement that this guard be angularly invariant. The virtual owner is outside it by construction. At a good transported point, (6) applies at \(Y=\lceil KX\rceil\); its exponential multiplier stays bounded because all guard prime factors are at most \(X\). Reflection leaves each \(\sigma_d\) unchanged. Where available, take the better of the coefficient in (6) and \(e/\mathcal P_Y(S_d)\) from short packing, using their respective estimates type by type.

For a particularly simple sufficient condition, suppose the relevant guard types all have the quantity \(q e^{3T_F(q,s)}/\log Y\) bounded uniformly, for each fixed \(K\) and \(Y=\lceil KX\rceil\). Then the stage costs only \(O_K\big(\mu(U_{j,X}\setminus V_{j,X}) H_X\big)\), with the *actual* guard width. A uniform vanishing tail for the sum of these widths and the usual bad-owner condition therefore prove logarithmic density. This permits mismatched old phases even if completing their unit orbits would have filled out most of the guard. If the relevant types have very large reduced period or heavily used mixing primes, this sufficient condition can fail and (2) can be weak. No unconditional estimate on arbitrary phase traffic follows.

**Scale check:** take prime \(Q=q\), one distinct prime modulus \(p\in(q,2q)\) in \(D\), and a single unit residue for \(R\), with \(\log Y=q^2\). The covered measure in \(R\) is \(1/(pq)\). Formula (5) uses \(\lambda=1/(q-1)\) with relative error \(O(1/q)\), so (6) has the correct order \(O(\log Y/(pq))\). The short-packing bound alone has order \(\log Y/(p\log q)\): with one angle it packs about \(\log q\) reciprocal weight, not \(q\). The scale of the new bound is real, since harmonic summation on the single progression of step \(pq\) gives \(\log Y/(pq)+O(1/p)\). Conversely for a lone residue 1 mod \(q>Y\), an initial hit at 1 shows why angular mixing cannot be asserted uniformly on arbitrarily large unit moduli.

## 4. Used primes can mix too, at a conditional influence cost

Select any \(\mathcal L\) with \(p\nmid q\), now allowing used primes. In the same conditional product law on \(O_d\), write \(Z\) for all nonselected lower/excess coordinates and \(U\) for the selected coordinates. Put \(f=1_M\), \(g=1_{\{N/d\bmod q\in S_d\}}\), and
\[
\alpha_d=\mathbb E_s[f\mid O_d],\qquad
\Delta_d=\mathbb E_s[\operatorname{Var}_U(f\mid Z,O_d)\mid O_d].
\]
Even though \(f\) can depend on \(U\), for every fixed \(Z\) the conditional angular probability \(p_Z=\mathbb E_U g\) is at most the same \(\sigma=\sigma_s(S_d,\nu)\) from (1). Writing \(a_Z=\mathbb E_U f\), the positive covariance is bounded by \(a_Z(1-a_Z)\) from \(\mathbb E[(f-a_Z)g]\le(1-a_Z)\mathbb E f\). It is also at most \(\sqrt{a_Z(1-a_Z)p_Z(1-p_Z)}\). Averaging gives the unconditional-on-\(Z\) inequality
\[
 \mathbb P_s(M\cap R\mid O_d)
 \le \sigma\alpha_d+\min\{\Delta_d,\sqrt{\sigma\Delta_d}\}. \tag{7}
\]
Free-prime independence is the special case \(\Delta_d=0\).

There is an activation-independent witness bound on \(\Delta_d\). At a hit on \(O_d\), call a chosen prime \(p\) *indispensable* if removing **all excess** \(p\)-valuation above the type floor eliminates every witnessing modulus. Equivalently, every divisor from \(D\) witnessing the hit uses some of this excess. No cost is paid if one witness survives that removal. Tensorize the Bernoulli variance over the independent \(U\)-coordinates. With all other coordinates fixed, \(f\) is a monotone threshold on the excess exponent; its variance is at most its mean on the nonconstant thresholds. This mean is exactly the conditional probability of \(p\) being indispensable on a hit. Consequently
\[
\Delta_d\le \alpha_d\,\mathbb E_s[
  \#\{p\in\mathcal L:p\text{ indispensable}\}\mid M,O_d].
\]
The tensorization for an infinite set follows by finite-coordinate approximation. If the conditional expected indispensable count is at most \(\epsilon_d\), one may use \(\min(1,\sigma+\epsilon_d)\) in place of \(\sigma_d\) in (6). This can exploit overlapping witnesses even if the union of their prime supports contains all candidate mixing primes. It does not assume independence between unit angles and modulus membership at any used prime.

**Next obligation.** Bound the indispensable-prime cost relative to actual late first-hit width while retaining enough character directions for (2) to mix at a moving guard. Neither merely using or merely missing many primes suffices.
