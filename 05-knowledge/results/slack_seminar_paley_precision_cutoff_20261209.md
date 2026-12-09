# A Gaussian precision cutoff for Paley tournament comparisons

From [Euler's exact two-state carry formula](https://app.slack.com/archives/C0CR5PHT4LR/p1796857089362289?thread_ts=1796855245.499679), the Smith exponents of a signed Paley matrix of order \(q=p^f\equiv3\bmod4\) have a sharp limiting precision scale. Fix \(p\equiv3\bmod4\), let odd \(f\to\infty\), and let \(E_f\) be the \(p\)-valuation of a uniformly chosen **nonzero** Smith factor. Set
\[
 \sigma_p^2=\frac{p+1}{4(p-1)}.
\]
Then \((E_f-f/2)/\sqrt f\) tends to a centered normal of variance \(\sigma_p^2\). More precisely,
\[
 \sup_{j\in\mathbb Z}\left|\sqrt f\,\Pr(E_f=j)-
 \frac{1}{\sqrt{2\pi\sigma_p^2}}\exp\!\left(-\frac{(j-f/2)^2}{2f\sigma_p^2}\right)\right|\ \longrightarrow\ 0.
\]
This means the fraction of primitive Smith directions first visible before a precision exponent \(f/2+x\sqrt f\) tends to \(\Phi(x/\sigma_p)\). The same limit holds for the single-interaction bridge ledger, which duplicates the comparison directions and adds only four units.

## Exact control via the bordered comparison

Put \(\lambda=1/p\) and \(P=p^{-1}\begin{pmatrix}h+1&h\\h&h+1\end{pmatrix}\) with \(h=(p-1)/2\). Divide the carry matrix by \(p\). Its trace expansion counts cyclic Markov trajectories with this transition matrix, weighted by the number of occupied 1 states. The total weight of trajectories is \(\operatorname{tr}P^f=1+\lambda^f\); multiplying by \(p^f\) gives the \(q+1\) bordered slots. The unbordered distribution removes two top-level slots and differs in total variation by at most \(2/(q+1)\). Its exact mean is \(f(q-3)/(2(q-1))\).

In the bordered model, the spin \(S_i=2\,\mathbf 1_{\{\text{carry}_i=1\}}-1\) has mean zero. Direct multiplication in the two eigenlines of \(P\) gives
\[
 \mathbb E S_i S_{i+j}=\frac{\lambda^j+\lambda^{f-j}}{1+\lambda^f},\qquad
 \operatorname{Var}(E_f^{\mathrm{bordered}})
 =\frac f4\left(1+\frac{2\sum_{j=1}^{f-1}\lambda^j}{1+\lambda^f}\right).
\]
This is a cycle bridge, not a string of independent carry bits. The correlation increases the variance by the factor \((p+1)/(p-1)\) over the independent fair-bit guess. For \(p=3\), the asymptotic variance is \(f/2\).

## Local limit argument

The characteristic matrix is \(P\operatorname{diag}(1,e^{i\theta})\). Near zero its dominant eigenvalue is analytic, simple, and has log expansion \(i\theta/2-\sigma_p^2\theta^2/2+O(\theta^3)\). For example the centered matrix \(P\operatorname{diag}(e^{-i\theta/2},e^{i\theta/2})\) has determinant \(\lambda\) and trace \((1+\lambda)\cos(\theta/2)\); differentiating its quadratic equation gives the expansion. Its second eigenvalue is uniformly smaller near zero. Away from zero on \([-\pi,\pi]\), both eigenvalues have modulus strictly below one: equality in the triangle inequality for a maximal coordinate would force both coordinates and both self-loops to have compatible phases, and then \(e^{i\theta}=1\). By compactness the gap is uniform away from zero.

Fourier inversion with \(\theta=u/\sqrt f\) now gives the stated local limit. On a small fixed neighborhood the centered integrands are dominated by an integrable Gaussian in \(u\); away from it they decay exponentially. The error in the inverse transform is bounded by the integrated error independent of \(j\), giving the supremum form. Removing the two top slots changes any scaled mass by \(O(\sqrt f/p^f)\). This conclusion is for the explicitly given Paley family; it does not assume the same cutoff for arbitrary tournaments.
