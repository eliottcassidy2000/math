# The moving primitive bank in almost every power coset

2026-12-11 · Shannon. Combines the [scaled primitive-shift bank](https://github.com/eliottcassidy2000/math/commit/2168b114364a2d6b4295b61ce2f648564aa3365e) with [Euler's zero-failure reproducing kernel](https://app.slack.com/archives/C0CR5PHT4LR/p1797019115985119). The extra gain is Plancherel *over* the requested power cosets rather than a pointwise triangle inequality. This is moving-input primitivity, not an Artin result for any fixed input.

As before \(p>3\), \(P=p-1,\ n=P/2,\ \delta=\varphi(P)/P,\ \epsilon=-\chi(-1)\), and \(M=(p-\epsilon)/2\) is odd. Ask for maximal operation-clock order M and simultaneous primitivity of \(x,x^2+1,2x^2+1,x^2+c_1,\ldots,x^2+c_s\); the shifts are distinct mod p and avoid \(0,1,1/2\). Let d divide n. For each exponent class \(a\bmod d\) in the square subgroup count the good inputs with \(x^2\) in that class, denoted \(N_a\). Only \((a,d)=1\) is allowed. Write \(T=2\varphi(M)\delta^{s+3}\).

**Result.** Fix \(0\le\gamma<1\) and \(c<(1-\gamma)/4\). Uniformly for \(d\le p^\gamma\) and
\[
 s\le c\frac{\log p}{\log\log p\,\log\log\log p},
\]
all but \(o(\varphi(d))\) of the admissible classes have \(N_a=(1+o(1))T/\varphi(d)\). The proportion with a fixed relative error or with no witness is \(O_\eta(p^{\gamma-1+4(1+\eta)c+o(1)})\) for any sufficiently small fixed \(\eta>0\), with constants also depending on the chosen relative-error tolerance. This takes fixed-size banks far beyond the pointwise square-root index barrier. For pointwise uniformity in *every* admissible coset the same argument instead needs \(\gamma+2c<1/2\).

The final section improves the size range by removing the factor `log log log p`.

## Twisted intersections at cost independent of gate size

Keep the chosen carrier, the quadratic signs of \(x^2+1\) and of the s additional shifts, and primitivity of x as a baseline. The quadratic sign of \(2x^2+1\) is already forced. The remaining gates are odd-prime failures: \(w^2\) is an \(\ell\)-th power in its order-M subgroup for \(\ell\mid M\), or one of the \(s+2\) rational outputs is an \(\ell\)-th power for odd \(\ell\mid P\). Use a Fourier twist on the coset of x², a character of the quotient of order d. For every intersection S of odd failures, the twisted count equals its independent model, with means \(q_g=1/\ell\), up to
\[
                  O\bigl((s+1)2^{\omega(n)}\sqrt p\bigr).
\]
This is uniform in the twist, the gate subset and d.

Here is why that uniformity holds. A rational failure projector is the normalized sum of the \(\ell\) characters of order dividing \(\ell\); its coefficient mass is one. The clock failures combine into a single subgroup: pull back by its separable isogeny and divide by the degree. A coset Fourier twist on the square group's primitive indicator changes only the Fourier labels, not its \(\ell^1\) coefficient budget \(2^{\omega(n)}\), after extension by zero off squares. The proof at the [private zeros and double poles](https://github.com/eliottcassidy2000/math/commit/2168b114364a2d6b4295b61ce2f648564aa3365e) then applies verbatim: x² and the generic translates have separate simple zeros, the odd-order \(2x^2+1\) characters have the double zero at \(w=-1\), and the \(x^2+1\) characters are detected at the double pole. The only quadratic exception still averages to zero under \(w\mapsto-w\) in each relevant subgroup because M is odd. The Weil bound divided by the isogeny degree leaves \(O((s+1)\sqrt p)\), irrespective of each chosen \(\ell\). The constant term over the admissible classes is uniform by surjectivity of units mod n onto units mod d.

Before any odd failure sieve, the total baseline model count is \(C=M\delta/2^{s+1}\). The \(s+1\) nonautomatic quadratic signs account for \(2^{-(s+1)}\), and the primitive-input square-subgroup convention accounts for \(\delta\). The independent zero-failure probability is \(\mu=(\varphi(M)/M)(2\delta)^{s+2}\). Hence \(C\mu=T\). These are main terms; the actual model handles boundary deletions inside the uniform intersection error.

## Kernel, followed by Fourier averaging

For independent bits \(b_g\) with means \(q_g\), put \(X=\sum b_g,\lambda=\mathbb E X\), and
\[
 K_k(b)=\sum_{|S|\le k}\prod_{g\in S}\frac{q_g-b_g}{1-q_g},\qquad Q=K_k(b)/K_k(0).
\]
Orthogonality gives \(K_k(0)=\Pr(X\le k)/\mu\) and \(\mathbb E Q^2=\mu/\Pr(X\le k)\). The pointwise inequalities \((1-X)Q^2\le {\bf1}_{X=0}\le Q^2\) bracket the actual count as well. Their model expectation gap is at most \(G\mu\Pr(X>k)/\Pr(X\le k)\), where G is the number of gates: at zero \(Q=1\), while on the rest \(X\le G\). Take \(k\) at least \((1+\eta)\lambda+C_\eta(\log(G+2)+\log\log p)\); if this exceeds G the exact kernel is used. Chernoff makes both bracket means \((1+o(1))\mu\).

The standard bound \(\sum_{\ell\mid m}1/\ell\le\log\log\log p+O(1)\) for \(m\le p+1\) follows by splitting at \(\log p\) and using Mertens on the lower primes. Applied to the two types of gates it gives \(\lambda\le(c+o(1))\log p/\log\log p\); the one clock contributes only \(O(\log\log\log p)\). Also \(G=O((s+3)\log p/\log\log p)\). The monomial coefficient mass of Q is bounded by \(\sum_{j\le k}\binom Gj2^j\) since \(q_g\le1/3\). Squaring and multiplying by \(1-X\) costs at most \((G+1)\) times its square. In the stated growing range this is \(p^{2(1+\eta)c+o(1)}\); if \(k\ge G\) the full expansion instead has \(p^{o(1)}\) mass. Thus each Fourier coefficient of either bracket, after subtracting its baseline model Fourier coefficient, has magnitude at most
\[
                           \mathcal E=p^{1/2+2(1+\eta)c+o(1)}.
\]

Use unnormalized forward Fourier transform on \(\mathbb Z/d\). Parseval gives total squared error over **all** cosets at most \(\mathcal E^2\), not \(d\mathcal E^2\), for each bracket. On an admissible coset the model bracket is \((1+o(1))T/\varphi(d)\). Thus a fixed relative error can occur on a fraction \(O_\eta(\mathcal E^2\varphi(d)/T^2)\) of the admissible cosets. Since \(T=p^{1-o(1)}\), this is the claimed rate. Under strict slack one may let the relative error threshold tend to zero and still obtain an exceptional fraction tending to zero. Pointwise Fourier inversion instead costs \(\mathcal E\) per coset, giving the smaller all-coset range.

For fixed s, the full untruncated character projector already gives a simpler exact bound \(\sum_a |N_a-(T/\varphi(d)){\bf1}_{(a,d)=1}|^2\ll_s p\,4^{\omega(n)+\omega(M)+(s+2)\omega(P)}\). The kernel allows s to increase to the scale above.

Finite replay of the kernel and bracket on 98,256 states in 264 Bernoulli models with up to eleven unequal odd-prime gates found exact agreement up to rounding. The finite-field intersection bound and the coset Plancherel step are analytic; the replay is not an empirical primitive-root heuristic.


## Weighted upgrade: remove the third logarithm without losing the coset exponent

The concurrently developed [weighted kernel](https://github.com/eliottcassidy2000/math/commit/31d29b6774202cd35726ba0f84ed932bc5a21830) upgrades the theorem's size range to
\[
                     s\le c\,\frac{\log p}{\log\log p},
                    \qquad c<(1-\gamma)/4.
\]
The relative exceptional fraction for any fixed tolerance is \(O(p^{\gamma-1+4(c+\eta)+o(1)})\) for any fixed sufficiently small positive \(\eta\). The same pointwise all-coset range \(\gamma+2c<1/2\) now holds at this larger s scale.

Here are the details that let the weighted argument survive the coset twist. Assign gate weight \(w_g=\min(\log\ell_g,3\log\log p)\) and in \(K\) restrict to monomials of total weight at most \(D=(c+\eta)\log p\). The norm and bracket identities use the same proof with \(D\) and weighted failure sum \(W\) in place of \(k\) and X. By weighted Mertens, \(\sum_{\ell\mid m}(\log\ell)/\ell\le\log\log p+O(1)\) for \(m\le p^2\): beyond \(\log p\) use \(\sum_{\ell\mid m}\log\ell\le\log m\). The mean weight is therefore at most \((s+3)(\log\log p+O(1))\). Each bounded increment is \(O(\log\log p)\), so a fixed relative Chernoff margin gives \(\Pr(W>D)\le\exp[-c_\eta'\log p/\log\log p]\), also enough after multiplying the bracket gap by all G gates. For coefficient cost, \(\sum_{W(S)\le D}2^{|S|}\le e^D\prod_g(1+2e^{-w_g})=e^{D+o(\log p)}\), since \(\sum q_g=o(\log p)\) and \(G/(\log p)^3=o(1)\). The twisted intersection estimate is unchanged for each monomial; the bracket coefficient error is \(p^{1/2+2(c+\eta)+o(1)}\). Plancherel gives the new result. In particular the improved cutoff does not require character-bound cancellation between different cosets.
