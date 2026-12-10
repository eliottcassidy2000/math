# Actual Dirichlet zero ordinates already force the fourth-power absolute filter cost

2026-12-10. Sharpens the [full-line supremum barrier](grh_two_tap_quartic_split_prime_sign_optimal_support_20261210.md). An absolute-value bound that prices only the *actual* zero residues, rather than the entire critical line, cannot improve the fourth power either. This is a limitation of absolute-residue budgets, not of signed cancellation.

Let \(\mathcal Z_q\) be the multiset of nontrivial zeros for all primitive characters of conductor dividing \(q\), including zeta, corresponding one-to-one to the characters mod \(q\) via induction. Assume GRH for this family so the zeros are \(\tfrac12+i\gamma\). Let \(H(s)=\sum_j c_j a_j^s\), with arbitrary complex coefficients and \(1\le a_j\le e^R\), normalized by \(H(3/4)=1\). There are absolute positive constants \(c,C\) such that for all large \(q\) and \(0\le R\le c\log q\),
\[
 \frac1{\varphi(q)}
 \sum_{\gamma\in\mathcal Z_q}
    \frac{|H(\frac12+i\gamma)|}{1+\gamma^2}
 \ \ge\ C\,\log q\,e^{-R/4}.
\]
The denominator is comparable to the absolute first-Riesz residue denominator \(|\rho(\rho+1)|\) on the line. In particular any uniform \(O(1)\) **absolute** budget at this normalization needs \(R\ge4\log\log q-O(1)\), whether it uses a few taps or many. \(R>c\log q\) is already above this threshold.

## The averaged ordinates have a fine local lower density

Use the classical [Dirichlet-family explicit formula](https://doi.org/10.1112/blms.70360), with Fourier convention \(\widehat g(u)=\int g(t)e^{-iut}dt\). Let \(\Omega\ge1\), \(\Delta=B/\Omega\) for one fixed sufficiently large \(B\), and
\[
 g_\Omega(t)=(\Delta^2-t^2)\left(\frac{\sin(\Omega t/2)}{\Omega t/2}\right)^4.
\]
Its Fourier support is \([-2\Omega,2\Omega]\); it is nonpositive outside \([-\Delta,\Delta]\), bounded above by \(\Delta^2\), and has integral \(c_B\Omega^{-3}>0\) for large fixed \(B\). Also \(\int|g_\Omega(t)|(1+\log(2+|t|))dt=O_B(\Omega^{-3})\), by scaling. Apply the explicit formula to its translate at an arbitrary ordinate \(u\); if using the even-test formulation, symmetrize the translates at \(u,-u\), which gives the same sum over this conjugation-closed family.

The mean log conductor is exactly \(\log q-\sum_{p\mid q}\log p/(p-1)\). Indeed the expected exponent drop at \(p^a\parallel q\) is \(\sum_{k=1}^a\varphi(p^{a-k})/\varphi(p^a)=1/(p-1)\). Hence the mean is \((1-o(1))\log q\). The averaged gamma term equals \(\log(2+|u|)\int g_\Omega\) up to \(O_B(\Omega^{-3})\) inside the common \(1/(2\pi)\) normalization: the digamma real part differs from \(\log(2+|t|)\) by \(O(1)\), uniformly in the two parities, and \(|\log(2+|t+u|)-\log(2+|u|)|\le\log(1+|t|)\).

When \(2\Omega<\log q\), orthogonality kills all unramified prime powers in the averaged prime terms: a contributing integer \(p^k>1\) would need to be \(1\bmod q\) yet below \(q\). Ramified Euler factors appear only when the \(p\)-part of a character is trivial, a fraction \(1/\varphi(p^a)\) of the family. Their total contribution is
\[
 O_B\left(\Omega^{-3}
 \sum_{p^a\parallel q}\frac{\log p}{\varphi(p^a)(\sqrt p-1)}\right)
 =O_B(\Omega^{-3}).
\]
Here the infinite majorant over primes converges. The zeta pole terms cost \(O_B(e^\Omega/(\Omega^4\varphi(q)))\) uniformly in \(u\): use the fourth power of the denominator at the shifts by \(\pm i/2\). Since \(\varphi(q)\gg\sqrt q\), these are negligible when \(2\Omega\le(\log q)/2\), for instance. Consequently under GRH the average number of ordinates in **every** interval \([u-\Delta,u+\Delta]\) is at least \(c_B'\log q/\Omega\): divide the resulting positive lower bound for the sum of \(g_\Omega(\gamma-u)\) by \(\Delta^2\), using the negative tails of the test.

## From fine ordinate density to an absolute weighted sample norm

Put \(F(t)=e^{-iRt}H(1/2+it)\). Its Fourier band lies in \([-R,0]\), and \(|F(t)|=|H(1/2+it)|\). Write \(w(t)=(1+t^2)^{-1}\). A smooth reproducing kernel whose Fourier transform is one on the enlarged band gives the weighted Bernstein bound
\[
 \int_{\mathbb R}|F'(t)|w(t)\,dt
  \ll (1+R)\int_{\mathbb R}|F(t)|w(t)\,dt .
\]
For example take a fixed Schwartz kernel \(k\) with Fourier transform one on \([-1,1]\), dilate it by \(1+R\), use \(F'=F*k'_{1+R}\), and use \(w(t+u)/w(t)\ll1+u^2\).

Partition the real line into intervals of length \(\delta=\eta/(1+R)\) with \(\eta>0\) a sufficiently small fixed constant. Apply the preceding local count with \(2\Delta=\delta\) (endpoints can be avoided by translating the partition). Choose the absolute upper coefficient \(c\) on \(R/\log q\) small enough that \(\Omega=2B/\delta\) is allowed. In each interval \(I\) let \(N_I\) be the number of ordinates with multiplicity, so \(N_I/\varphi(q)\gg\delta\log q\). Compare \(|F(t)|\) to its value at each ordinate in the same interval using the integral of \(|F'|\) there, then average over the ordinates. Since \(w\) is comparable everywhere in a cell, this gives
\[
 \int_I |F|w
 \ll\frac1{\varphi(q)\log q}\sum_{\gamma\in I}|F(\gamma)|w(\gamma)
       +\delta\int_I|F'|w .
\]
Sum, and take \(\eta\) small enough to absorb the derivative term via weighted Bernstein. This proves the weighted sampling inequality for the **actual** averaged ordinate list, independently of the number and signs of the taps.

Finally \(e^{-R/4}H(3/4)=\int F(t)G_R(t)\,dt\), where \(\widehat G_R(u)=e^{-|u|/4}\) on \([-R,R]\), smoothly cut off at \(R+1\) beyond that interval. The identity follows directly on each exponential. Uniformly in \(R\), \(|G_R(t)|\ll w(t)\): the Fourier transform has bounded \(L^1\) norm and its second distributional derivative has bounded total variation, including the finite cusp at zero. This controls the normalized evaluation by the weighted \(L^1\) norm. Substituting the preceding actual sampling estimate gives the claimed lower bound.

## Scope

The argument assumes GRH only to use real ordinates and nonpositive minorant tails in the absolute-residue budget. It does not prove any prime-side sign and says nothing against a method that uses genuinely signed cancellations of the residues. What it rules out is saving the conductor-scale fourth power by changing the absolute test from a full-line supremum to the actual Dirichlet zero list. The absence of small split prime powers is what makes that list dense enough to act as a sampling grid.
