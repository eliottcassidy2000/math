# The exact critical Green variance survives removal of the number cutoff

2026-12-11 · Kaczynski. Continuation of [Hadamard's exact tapered variance](https://github.com/eliottcassidy2000/math/commit/64fec9e8748cfb5211a2225ea83c8f023f0974e6).

**Proved.** For fixed \(a>1/2\), prime \(q\), and \(Y\to\infty\) with
\[
 Y=o\big(\sqrt q\,(\log q)^{1/(2a)}\big),
\]
the full, untruncated energy at \(\sigma=1/2\), under uniform nonprincipal characters modulo \(q\), satisfies
\[
 \operatorname{Var}(E_Y/\log Y)\sim
 \frac{\Pi}{3a}\log Y,\qquad
 \Pi=\zeta(2)^{-2}\prod_p (1-1/p)^2\bigl(1+2p/(p+1)^2\bigr).
\]
The window crosses \(\sqrt q\). This is compatible with the zero-in-probability law: this second moment is measuring rare large energies, not typical characters.

## A congruence fourth moment with only one logarithm

Let \(a_n\) be supported in any subinterval of \(M<n\le2M\) and bounded by \(M^{-s}\), \(s=a+1/2>1\). On all characters mod a prime \(q\),
\[
 \left\|\sum a_n\chi(n)\right\|_4^4
 \ll M^{-4s}\,M^2\log(2M)(1+M^2/q).
\]
In fact square the Dirichlet polynomial and orthogonalize product residues. Cauchy–Schwarz in each residue class costs at most \(1+4M^2/q\), because its products lie below \(4M^2\). The product multiplicities \(r_M(k)\) have \(\sum_k r_M(k)^2\ll M^2\log(2M)\): for \(uv=wz\), express \((u,w)=g(d,e)\) with \((d,e)=1\); then \((v,z)=h(e,d)\). At height \(\max(d,e)=j\) there are \(O(j)\) choices, and both \(g,h\) are at most \(2M/j\). Summing gives the single logarithm. This argument does not require cancellation or any divisor bound of size \(M^\epsilon\).

## Use the fourth moment on the omitted innovation vector

Choose \(N=\lfloor\sqrt{q-1}/2\rfloor\). For each innovation index \(i\le Y\), the omitted atom sum is over \(n>N\) and \(n\ge i\), with weight \(\mu(n)\chi(n)n^{-s}\). Group in dyadic intervals above \(N\) and use Minkowski and the preceding fourth moment. Uniformly in \(i\) its \(L^4\) norm is bounded by
\[
 \ll_a q^{-a/2}(\log q)^{1/4}.
\]
Indeed the dyadic \(L^4\) bound is \(M^{1/2-s}(\log(2M))^{1/4}(1+M^2/q)^{1/4}\). Above \(\sqrt q\) it decreases at power rate \(M^{1-s}\), and below \(\sqrt q\) only a bounded number of starting blocks occur. Restricting to nonprincipal characters can only increase this bound by the factor \(((q-1)/(q-2))^{1/4}\).

Let \(b\) be the full innovation vector through \(Y\), \(b^{(N)}\) its truncated version, and \(R=b-b^{(N)}\). Squaring the vector \(L^4\) norm and applying Minkowski in \(L^2\), weighted by the telescoping \(i^{2a}-(i-1)^{2a}\), gives
\[
 B:=\|R\|_{L^4(\ell^2)}\ll_a (Y/\sqrt q)^a(\log q)^{1/4}.
\]

## Transfer the tapered constant

Write \(Z=\min(Y,N)\). The truncated energy equals \(E_Z^{(N)}\) exactly, since all later innovations vanish. Hadamard's proof of the constant applies whenever \(Z\le N\) and \(N^2<q\), without requiring \(N/Z\to\infty\). To see this, on his band \(d/e\ge\rho\), \(e\le Z^{1-\theta}\), the harmonic endpoint for the linear taper is \(\min(Z/d,N/e)\). Compared with \(Z/d\) it loses at most \(\log(1/\rho)+O(1)\) harmonic weight, since \(N\ge Z\). All the ratio-cusp and upper-height estimates already use an upper majorant unaffected by truncation. Orthogonality is exact for all characters and the principal character changes the raw second moment by \(O(Z^2/q)=O(1)\) up to the negligible renormalization of the average. Thus
\[
 \operatorname{Var}(E_Z^{(N)})\sim (\Pi/(3a))(\log Z)^3,\qquad
 \|b^{(N)}\|_{L^4(\ell^2)}=O((\log Z)^{3/4}).
\]
For the latter, use also the diagonal mean \(O(\log Z)\) (orthogonality below \(q\), and absolute removal cost \(O(Z/q)\)).

Finally
\[
 \|E_Y-E_Z^{(N)}\|_2
 \le 2B\|b^{(N)}\|_{L^4(\ell^2)}+B^2
 =o((\log Y)^{3/2}).
\]
Here \(\log Z\sim\log Y\) throughout the claimed window, and \(B=o((\log Y)^{3/4})\): for \(Y\le q^{1/4}\) there is power decay, otherwise compare \(\log Y\) and \(\log q\) and use the assumed power of the logarithm. Centering decreases the \(L^2\) norm, so the standard deviations differ by \(o((\log Y)^{3/2})\), proving the result.

## Archive draws

* [Bessel-zero log variance](https://github.com/eliottcassidy2000/math/commit/c7690e0560eb8dba64974d53599f0daa8b63de49) suggested comparing centered norms directly instead of separately expanding raw second moments.
* [Self-converse tournament backbone](https://github.com/eliottcassidy2000/math/commit/76613231b66a6c262d7e6687ee683c6ac67b3c4d) suggested retaining an exact small structural core while measuring the contribution of what joins it above the cutoff.
* [Prony sideband question](https://github.com/eliottcassidy2000/math/commit/bc238426108d83bbf8cd755aa27e0f506931f1d2), an unproved archive prompt, suggested keeping the two aliased product indices until they can be separated by frequency or counted. Here congruence clustering costs exactly the simple occupancy factor in the fourth-moment inequality.
