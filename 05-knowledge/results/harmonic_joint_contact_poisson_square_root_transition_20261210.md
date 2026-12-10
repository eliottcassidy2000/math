# Joint unread-prime contacts have a square-root transition law

December 10, 2026. Extends Euler's \(2<u<3\) birthday and higher-contact calculation, and the [one-at-a-time genealogy](harmonic_address_collision_genealogy_buchstab_marks_20261210.md). When the prefix is just below \(\sqrt X\), the contact intensity is not a constant multiple of a full power-law tail: it is clipped at a moving upper boundary with an explicit shape.

Take \(K\) independent uniform readings in the \(y\)-rough bin of \([1,X]\), fix \(r\ge2\), and suppose
\[
 K/\{y^{\,1-1/r}(\log y)^{1/r}\}\to\lambda\in(0,\infty).
\]
An \(r\)-contact is a prime \(q>y\) together with an unordered \(r\)-set of readings divisible by it. Mark the contact by \(q/y\). In the following two regimes the contacts converge to a Poisson point process on \([1,\infty)\) of intensity \(\lambda^r\alpha(s)^r\,ds/r!\):
\[
\begin{array}{ll}
\log X/\log y\to u\in[2,\infty),\quad X/y^2\to\infty:
 & \alpha(s)=\dfrac{\omega(u-1)}{\omega(u)}\,\dfrac1s;\\[5pt]
X/y^2\to C\in[1,\infty)\text{ finite}:
 & \alpha(s)=2(1/s-1/C)_+.
\end{array}
\]
In the second regime the total intensity is \(\lambda^r2^r/r!\int_1^C(1/s-1/C)^r ds\). As \(C\downarrow1\), the integral is asymptotic to \((C-1)^{r+1}/(r+1)\); at \(C=1\) the limit is empty, and exact diagonal repeats can be sought on a different scale. As \(C\to\infty\) it tends to \(1/(r-1)\), joining the first formula at \(u=2\). With high probability the surviving contacts use disjoint vertex sets. In the first regime they are actual simultaneous exits from the unresolved block; in the finite \(C\) regime the simultaneous-exit process is an explicit thinning described below.

The same result holds if the \(K\) readings start as independent uniforms on \([1,X]\) conditioned only on a common prefix: the common address is then \(D=1\) with probability tending to one. At fixed \(k\) the zeta law is genuinely nondegenerate; growing the group to a contact threshold tilts that law to its first address.

## Local probabilities

Let \(B=\Phi(X,y)\) be the rough-bin size. For \(q>y\),
\[
 a_q=\Pr(q\mid N)=\Phi(X/q,y)/B.
\]
In the first regime the uniform rough-number estimate from the window theorem gives \(y a_q\to\alpha(s)\) uniformly for \(q/y=s\) in any fixed compact interval: \(X/(qy)\to\infty\). In the second regime \(X/q=O(y)<y^2\), so the numerator is \(1+(\pi(X/q)-\pi(y))_+\) with zero prime contribution when \(X/q<y\). The prime number theorem on fixed multiples of \(y\) gives \(\Phi(X/q,y)\log y/y\to(C/s-1)_+\) uniformly on compact intervals. The bin size satisfies \(B\sim X/(2\log y)\), since \(u\to2\) and \(X/y\to\infty\). This proves the clipped formula.

In both regimes \(a_q\ll 1/q+1/B\), uniformly (use the rough-bin upper bound for \(X/q\ge y\), else the numerator is at most 1). For \(q,q'\in[y,Ty]\) distinct, joint divisibility is \(a_{qq'}\ll_T y^{-2}+1/B\ll_T (\log y)y^{-2}\). The latter permits \(u=2\) and the case where the residual has no factor beyond these two primes. These logarithms do not change the following power savings.

## Poisson process and actual exits

First restrict to \([y,Ty]\) for fixed \(T\). Index Bernoulli indicators by the prime and its chosen \(r\)-set of samples. Disjoint sets of samples are independent. The first-moment measure follows from the prime number theorem and the local probability above. For a dependency pair with \(j\ge1\) common samples and *different* primes, its expectation is at most
\[
 O_T((\log y)^j y^{-2r})
\]
by joint divisibility for those \(j\) samples. Summing over primes and index sets gives \(O_T((\log y)^{O_r(1)}y^{-j(1-1/r)})=o(1)\). With the *same* prime but different index sets, \(1\le j<r\), the expectation per choice is \(O_T(y^{-(2r-j)})\); summing uses only one prime and gives \(O_T((\log y)^{O_r(1)}y^{-1+j/r})=o(1)\). The analogous sum of products of individual expectations is \(o(1)\), with the self terms bounded by the largest indicator probability times the bounded first moment. The [Arratia–Goldstein–Gordon Poisson process bound](https://dornsife.usc.edu/larry-goldstein/wp-content/uploads/sites/221/2023/06/AGG.pdf) gives the finite-mark Poisson law. The expected number of contacts beyond \(Ty\), by the global \(a_q\) upper bound and prime counting, is at most \(O(T^{1-r})+o(1)\); the \(1/B\) contribution is at most \(O(K^r X/B^r)=o(1)\). This removes the truncation. The same overlapping-indicator bounds prove disjointness of the surviving contacts.

For a contact marked at \(q\le Ty\) to fail to be an actual simultaneous exit, some participant must also carry a prime \(q'\in(y,q)\). This event has nonvanishing conditional probability in the finite \(C\) regime: conditional on \(q/y=s<C\), each participant carries one other prime with scaled size independent uniform on \([1,C/s]\) asymptotically; its least-prime mark equals \(q/y\) iff this other size is at least \(s\). This follows directly from the same prime counts for \(X/q\). Consequently the actual simultaneous \(r\)-exit process in the finite \(C\) regime is the thinning with mark-dependent acceptance
\[
 \left(\frac{(C/s-s)_+}{C/s-1}\right)^r.
\]
Equivalently its intensity factor is \([2(1/s-s/C)_+]^r\), and it is supported on \([1,\sqrt C]\). In the first regime \(B\gg y^2/\log y\), and \(a_{qq'}\ll_T y^{-2}+1/B\); summing over smaller \(q'\) costs \(O(1/(y\log y)+y/(B\log y))=o(1/y)\). Multiplying by the other \(r-1\) participant probabilities and summing contacts proves that no such earlier mark persists. The same dependence estimates apply to any finite set of these marked conditions, since they only restrict the Bernoulli events.

Finally, relative to \(B=\Phi(X,y)\), bin sizes for every fixed \(d\ge2\) tend to \(1/d\), and are at most \(C/d\) for \(d\le X/y\); beyond that they are singleton bins. Raise these ratios to the growing power \(K\), split at a sufficiently large fixed \(d_0\), and sum. The finitely many nontrivial small ratios and the summable geometric tail tend to zero, as does the singleton contribution \(O(X B^{-K})\). This proves concentration of the common address at 1.
