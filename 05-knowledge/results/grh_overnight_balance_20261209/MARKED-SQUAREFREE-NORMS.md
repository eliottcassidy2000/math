# A single marked prime factor detects the missing cubic GRH

**13:10 UTC research pass, 9 Dec 2026.** Write \(A(s)=\zeta_{\mathbf Q(\sqrt[3]2)}(s)/\zeta(s)=\sum a_n n^{-s}\). This is not a proof of cubic GRH. It moves the estimate from primes alone to *all squarefree norms, with one marked rational prime factor*. The analogous unmarked sum is already controlled unconditionally, including after squarefree restriction.

Inputs and adjacent routes: [level-108 paired norm forms](../grh_overnight_level108_theta_mellin_20261209/README.md) give \(\sum_{n\le x}a_n=O(\sqrt x)\); [short-prime windows](../grh_overnight_short_prime_window_20261209/README.md) instead mark only primes; [exact square correction](SQUARE-ORBIT-PASCAL.md) uses the same character-square identity; [the signed selector](SIGNED-PASCAL-SELECTOR.md) uses a mark to expose a zero hidden by a projection. Here the mark is infinitesimal: the first derivative of a factor-counting polynomial. Standard Artin Euler factors can be read in [Li's notes](https://www.math.columbia.edu/~plei/docs/short/artin.pdf).

## 1. The unmarked squarefree row cancels unconditionally

At \(p\ge5\) let \(\chi=\chi_{-3}\), \(a=a_p\in\{2,0,-1\}\), and \(t=p^{-s}\). The local factor is \((1-at+\chi(p)t^2)^{-1}\), and \(a^2=1+\chi(p)+a\) on all three \(S_3\) classes. At 2 and 3 the local factor is 1. It follows that
\[
D_1(s):=\sum_n\mu^2(n)a_n n^{-s}=A(s)H_1(s),
\qquad (H_1)_p=1-(1+a_p)t^2+a_p\chi(p)t^3.
\]
The absolutely convergent Euler correction has no linear term. If \(h_1\) denotes its Dirichlet coefficients, then
\[
\sum_{m\le X}\frac{|h_1(m)|}{\sqrt m}
\le
\prod_{5\le p\le \sqrt X}\left(1+\frac{|1+a_p|}{p}+\frac{|a_p|}{p^{3/2}}\right)
\ll \log(2X).
\]
Indeed the three values of \(|1+a_p|\) are \(3,1,0\) on classes of densities \(1/6,1/2,1/3\); thus its prime harmonic sum is \(\log\log Y+O(1)\) by fixed-field Chebotarev–Mertens. The paired-form bound and Dirichlet convolution now give
\[
\sum_{n\le X}\mu^2(n)a_n=O(\sqrt X\log(2X)).
\]
So improving the lattice argument only enough to remove rational prime squares does not recover the missing analytic information.

## 2. The first mark is qualitatively different

Let \(\omega(n)\) count distinct rational primes. For \(z\) near 1, define
\[
D_z(s)=\sum_n\mu^2(n)a_n z^{\omega(n)} n^{-s}
      =\prod_{p\ge5}(1+z a_p p^{-s}).
\]
For \(\Re s>1\), write \(D_z=A^zH_z\) with
\[
\log H_z(s)=\sum_{p\ge5}\{\log(1+z a_p p^{-s})+z\log(1-a_p p^{-s}+\chi(p)p^{-2s})\}.
\]
Each log uses its expansion at \(p^{-s}=0\) (factor the quadratic into two unit roots). In a sufficiently small complex disk about \(z=1\) the linear terms cancel, all local logs exist, and the remaining series converges locally uniformly in \(\Re s>1/2\). The disk can be uniform: \(2/\sqrt5<1\). Both \(H_z\) and its log derivative in \(z\) are bounded on every closed smaller right half-plane, and \(H_z\) has no zeros there. Thus for the one-mark series
\[
G(s)=\sum_n\mu^2(n)a_n\omega(n)n^{-s}
 =A(s)H_1(s)\big(\log A(s)+J(s)\big),\quad J(s)=\left.\partial_z\log H_z(s)\right|_{z=1}.
\]
Only \(\log A\) can have nonzero monodromy. If \(\rho\) is a zero of multiplicity \(m\) in the open right half-plane, on a punctured neighborhood reached by continuation from \(\Re s>1\), \(G\) has a nonzero \((s-\rho)^m\log(s-\rho)\) term. A loop adds \(2\pi im A(s)H_1(s)\), not identically zero. Even a multiple zero cannot be hidden by the prefactor \(A(s)\). This proves:
* \(G\) extends single-valuedly holomorphically to \(\Re s>1/2\) exactly when the target GRH holds, using the functional equation.
* For any fixed real irrational \(0<z<1\), \(D_z\) has the same equivalence: the multiplier of \(A^z\) around that zero is \(e^{2\pi i m z}\ne1\). A rational \(z\) alone can miss zeros whose orders clear its denominator.
* The mirror version is a pole test instead of a monodromy test: \(D_{-1}=\sum\mu(n)a_n n^{-s}=A^{-1}H_{-1}\), with \(H_{-1}\) treated by the same convergent local-log construction. The \(\omega\)-mark avoids inserting any Möbius sign into the observable.

These are exact right-half-plane assertions, not just local horizontal continuation to a real point. There is no unconditional estimate on \(G\) at the critical exponent yet.

## 3. One fixed, arbitrarily short smoothing suffices

For any fixed \(h>0\), let \(w\) be the fourth multiplicative convolution (measure \(du/u\)) of \(b(u)=u^{-1/2}\mathbf1_{[1,e^h]}(u)\). Its Mellin transform is
\[
W(s)=\int_0^\infty w(u)u^s\frac{du}{u}
     =\left(\frac{e^{h(s-1/2)}-1}{s-1/2}\right)^4.
\]
It is nonnegative as a physical weight, supported in \([1,e^{4h}]\), and its transform has no zeros in \(\Re s>1/2\). Fix one such \(h\), e.g. \(h=\log(25/24)/4\) for the old dilation, and write
\[
S_\bullet(X)=\sum_n\mu^2(n)a_n\omega(n)\,w(n/X).
\]
Then target GRH is equivalent to \(S_\bullet(X)=O_{h,\epsilon}(X^{1/2+\epsilon})\) for every \(\epsilon>0\). In fact \(W(s)G(s)=\int S_\bullet(X)X^{-s}\,dX/X\) first for \(\Re s>1\); the bound extends this holomorphically past any hypothetical right-hand zero, and \(W\) cannot hide it.

Conversely the paired-lattice partial sums give \(A(s)=O_\epsilon(1+|s|)\) in a closed right sub-half-plane. Under target GRH its logarithm, with the branch from the Euler region, is \(O_\epsilon(\log(2+|t|))\) on \(1/2+\epsilon\le \sigma\le2\): apply Borel–Carathéodory in disks centered at \(2+it\) with radii strictly between the distance to the target line and \(3/2\), using the bounded Euler log at each center and the lattice upper bound on the larger circle. Mellin inversion can then be shifted to \(1/2+\epsilon\), since \(W(s)=O_{h,\epsilon}((1+|t|)^{-4})\) on the strip. This proves the bound. The same smoothing and bound work for the irrational fugacity criterion in §2, where for a real \(z\) the modulus \(|A^z|=|A|^z\) under GRH.

## 4. What still needs proving

Let \(c(n)=\mu^2(n)a_n\). Marking a factor gives the exact disjoint-incidence identity
\[
c(n)\omega(n)=\sum_{\substack{pm=n\\p\nmid m}}a_p c(m).
\]
Consequently every marked window can be read as a sum of many paired geometric counts with \(n\) ranging over a short interval, rather than requiring primality of \(n\). But taking absolute values over the mark loses far more than the allowed square-root budget: even the unconditional \(O(\sqrt x\log x)\) count for each unmarked inner row has a \(p^{-1/2}\) scaling, not a \(p^{-1}\) scaling. The coprimality variant with \(p\nmid m\) costs a uniformly bounded multiplier (expand \(1/(1+a_p p^{-s})\) in a geometric series at \(1/2\)), so it is not the lost factor. One must couple the windows across the marked primes, or derive a bound on the factor-count tilt rather than only at \(z=1\). A formal analytic interpolation from unmarked integer values supplies no such bound.
