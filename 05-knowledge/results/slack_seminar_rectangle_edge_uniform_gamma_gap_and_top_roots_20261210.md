# One gamma ratio controls the real edge gaps all the way to the top

The [diffusive crossover and macroscopic prefactor](slack_seminar_rectangle_edge_root_diffusive_phase_20261210.md) describe the interior of the edge-root ladder. Using the **first omitted numerator index** as the clock gives one uniform formula for both rails beyond the crossover, including the last fixed number of roots at the top.

Let \(C_\ell(u)=[z^\ell]e^{2u\operatorname{arsinh}z}/(1+z^2)\). On \(C_{2n}\) the \(i\)-th positive root has upper slot endpoint \(b=i\); set \(x=n+1\). On \(C_{2n-1}\), ignoring the root zero, the \(i\)-th positive root has \(b=i+\tfrac12\); set \(x=n+\tfrac12\). Write \(\epsilon=b-u\). In either case \(x-b\ge1\). For any sequence of these roots with \(b/\sqrt{x}\to\infty\),
\[
\boxed{\displaystyle
\epsilon\ \sim\ \frac{b}{\sqrt\pi\,x^2}
\frac{\Gamma(x+1/2)\Gamma(x+1)}
     {\Gamma(x-b)\Gamma(x+b)} .}
\]
The formula is uniform along such sequences, without requiring \(b/x\) to stay away from 1.

## Exact common tail and endpoint domination

Put
\[
A(t,u)=\frac{\Gamma(t-u)\Gamma(t+u)}{\Gamma(t+1/2)\Gamma(t+1)}.
\]
The sine and cosine tail formulas, with the half-integer reindexing on \(C_{2n-1}\), give exactly
\[
\cot(\pi\epsilon)=\frac{u}{\sqrt\pi}\sum_{j\ge0}A(x+j,u).
\]
This is the [previous exact tail identity](slack_seminar_rectangle_edge_root_diffusive_phase_20261210.md) in a single index, using the [gamma reflection and duplication identities](https://dlmf.nist.gov/5.5).

Set \(\theta=u/x,\ \lambda=x\theta^2\). The consecutive ratio is
\[
r_j=\frac{(x+j)^2-u^2}{(x+j+1/2)(x+j+1)}.
\]
For \(0\le j\le x\), it is at most \(q=1-\theta^2/4\) and differs from \(1-\theta^2\) by \(O((1+\theta^2 j)/x)\), with absolute constants. Telescoping the products of ratios bounds the summed error from replacing the initial tail by a geometric series by
\[
O\!\left(\frac1x\sum_{j\ge1}q^{j-1}(j+\theta^2 j^2)\right)
=O\!\left(\frac1{x\theta^4}\right)
\]
relative to the first term \(A(x,u)\). The geometric sum is \(\theta^{-2}\), so the relative error is \(O(1/\lambda)\). Beyond the first \(x\) steps, bound each subsequent ratio by the corresponding ratio at \(u=0\). Its products decay like \(((x+j)/(2x))^{-3/2}\), directly from \(r(t,0)=1-3/(2t)+O(t^{-2})\). The far tail relative to \(A(x,u)/\theta^2\) is therefore \(O(\lambda e^{-c\lambda})\). Consequently
\[
\sum_{j\ge0}A(x+j,u)\sim A(x,u)/\theta^2
\]
as soon as \(\lambda\to\infty\), including \(\theta\to1\).

The right side of the cotangent equation tends to infinity. For \(\theta\le1/2\) this follows from [Stirling's formula](https://dlmf.nist.gov/5.11), or the lower bound \(A(x,u)\gg x^{-3/2}e^{u^2/x}\). For \(\theta>1/2\), monotonicity of \(A(x,u)\) in \(u\) gives exponential growth by using \(u=x/3\). Hence \(\epsilon\to0\). Replacing \(u\) by \(b\) in the gamma ratio is legitimate: the logarithmic derivative in \(u\) is bounded when \(u\le x/2\), and is \(O(\log x)\) otherwise because \(x-b\ge1\); in the latter regime the gap is already exponentially small. Invert cotangent to obtain the displayed formula.

## Consequences at the three scales beyond the crossover

* **Moderate deviation.** If \(b/\sqrt x\to\infty\) but \(b=o(x^{3/4})\), the formula becomes
  \[
  \epsilon\sim \frac{b}{\sqrt{\pi x}}\,e^{-b^2/x}.
  \]
  This matches the large-argument tail of the \(\operatorname{erfi}\) crossover. At larger sublinear addresses the exact gamma ratio retains the growing quartic term in the exponent.
* **Bulk.** If \(\rho=b/x\) stays away from zero and one, the same expression is
  \[
  \epsilon\sim \rho\sqrt{\frac{x(1-\rho^2)}{\pi}}\,
  e^{-xI(\rho)},\qquad I(\rho)=(1+\rho)\log(1+\rho)+(1-\rho)\log(1-\rho).
  \]
  Converting from \(x\) to a common unshifted truncation parameter recovers the differing half-step prefactors in the earlier result.
* **Fixed depth from the top.** If \(x-b=\ell\) is a fixed positive integer, duplication gives
  \[
  \epsilon\sim \frac{2^{\ell+1}x^\ell}{(\ell-1)!\,4^x}.
  \]
  In particular the largest positive root of \(C_{2n}\) lies below \(n\) by \(\sim(n+1)4^{-n}\), while the largest nonzero root of \(C_{2n-1}\) lies below \(n-\tfrac12\) by \(\sim2(n+\tfrac12)4^{-n}\).

Thus the two rails have one tail kernel when indexed by the *first omitted site*. The apparently different prefactors come from forcing that integer or half-integer start into a shared clock.
