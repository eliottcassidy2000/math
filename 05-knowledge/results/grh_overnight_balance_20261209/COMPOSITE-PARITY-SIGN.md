# A one-sided, composite-only test for the cubic GRH

**14:10 UTC, final overnight pass.** Let \(A(s)=\zeta_{\mathbf Q(\sqrt[3]2)}(s)/\zeta(s)=\sum a_n n^{-s}\). The [one-mark argument](MARKED-SQUAREFREE-NORMS.md) still sums over primes as well as composite norms and asks for two-sided control. A two-port decomposition by distinct-factor parity removes both requirements. It applies on the same fixed \(25/24\) window. The **estimate itself** is not proved.

Let \(c(n)=\mu^2(n)a_n\), and let \(\omega(n)\) count distinct rational prime factors. Fix \(h=\log(25/24)/4\), and use the nonnegative weight \(w\) of the one-mark note, with support \([1,e^{4h}]\) and transform
\[
W(s)=\left(\frac{e^{h(s-1/2)}-1}{s-1/2}\right)^4.
\]
Write \(S_{\rm e}(X)\) for the signed sum \( \sum_{n\ge2,\ \omega(n)\ {\rm even}}c(n)w(n/X)\); its support consists exclusively of **squarefree composite integers**. Write \(S_{\rm o}\) for the corresponding odd port, which does include primes.

**Theorem.** Target GRH is equivalent to the single lower bound
\[
\text{for every }\epsilon>0,\qquad
S_{\rm e}(X)\ \ge -C_\epsilon X^{1/2+\epsilon}
\quad\text{for all sufficiently large }X.
\]
The corresponding upper bound alone also works, as does the same bound in either direction for the odd port. The two ports' sum already satisfies \(S_{\rm e}+S_{\rm o}=O(\sqrt X\log X)\) unconditionally. The same theorem holds if one first forbids any fixed finite list of rational prime factors. Thus primes need never occur as summation indices in the test, and no fixed set is needed even as hidden factors. The signs remaining in \(a_n\) are the actual cubic Frobenius signs; this is not an unsigned count.

## Exact algebra and the missing estimate

For \(\Re s>1\),
\[
D_+(s)=\sum_nc(n)n^{-s}=A(s)H_+(s),\qquad
D_-(s)=\sum_n(-1)^{\omega(n)}c(n)n^{-s}=\frac{H_-(s)}{A(s)}.
\]
In this right half-plane \(H_-=D_- A\), and its local factor is
\((1-a_p p^{-s})/(1-a_p p^{-s}+\chi_{-3}(p)p^{-2s})\).
Both \(H_\pm\) are nonvanishing holomorphic on \(\Re s>1/2\) with bounded logarithms on smaller closed right half-planes: numerator and denominator have no local zeros there, their log-linear terms agree, and the difference is \(O(p^{-2\sigma})\). At \(2,3\) everything is trivial. For a fixed forbidden list divide \(D_\pm\) by the corresponding finite products \(\prod(1\pm a_p p^{-s})\), again nonvanishing and bounded away from zero on each such half-plane. The square-root log bound for \(D_+\) survives: the associated finite correcting inverse has finite absolute Dirichlet norm at \(1/2\).

Let
\[
E(s)=\tfrac12(D_+(s)+D_-(s))-1,\qquad
O(s)=\tfrac12(D_+(s)-D_-(s)).
\]
They count the two ports, removing \(n=1\) from the even one. If \(A\) has a zero \(\rho\) of order \(m\) in \(\Re s>1/2\), both have an exact pole of order \(m\) there, and their leading coefficients are opposite. There is no finite Euler-factor cancellation. This is stronger local detection than the logarithmic branch of the one-mark test.

The crucial extra input is that **there are no real zeros of \(A(s)\) in this region**, independently of target GRH. Indeed the [level-108 eta identity and Mellin representation](../grh_overnight_level108_theta_mellin_20261209/README.md) give its completed values as the strictly positive transform of an even positive density on the entire real axis. The gamma factor is positive for \(s>1/2\). Consequently \(WE\) and \(WO\) are holomorphic along the real segment \(s>1/2\), whether or not they have nonreal poles.

The Mellin transform of \(S_{\rm e}(X)\) is \(W(s)E(s)\) initially on \(\Re s>1\), with a harmless entire correction when restricting \(X\ge X_0>0\) (the series is zero for \(X<e^{-4h}\)). Suppose the lower bound holds, and choose \(\theta=1/2+\epsilon<\Re\rho\). The transform of the eventually nonnegative function \(S_{\rm e}(X)+C_\epsilon X^\theta\), restricted to large \(X\), extends along the real axis down to \(\theta\). [Landau's theorem for nonnegative Mellin transforms](https://personal.math.ubc.ca/~gerg/teaching/592-Fall2018/papers/1986.Kaczorowski_1.pdf) forces absolute convergence and thus holomorphy in \(\Re s>\theta\), contradicting the pole since \(W(\rho)\ne0\). The negative of the row gives the upper-bound version. The functional equation gives line confinement once the right half-plane is zero-free.

Conversely, under target GRH both \(A(s)\) and \(1/A(s)\) are \(O_\epsilon((1+|t|)^\epsilon)\) on each fixed strip bounded away from \(1/2\). For clarity, the bound needs no additional conductor-uniform theorem here: the paired-lattice bound gives polynomial growth; Borel–Carathéodory applied in disks about \(2+it\) gives \(|\log A(s)|\ll_\delta\log(2+|t|)\) for \(\Re s\ge1/2+\delta\) up to 2 as in the one-mark note. Apply three-lines to \(z\mapsto e^{(z-1)^2}\log A(z+it)\) on the strip \(1/2+\delta\le\Re z\le2\); the boundary suprema are \(O_\delta(\log(2+|t|))\) and \(O(1)\). Hence on any fixed strictly inner strip at height \(t\) the canonical log is \(O((\log(2+|t|))^{1-\eta})\) for some \(\eta>0\). Exponentiating both signs gives subpolynomial growth. Shift the inverse Mellin contour using \(W(s)=O((1+|t|)^{-4})\); both signs of both rows are then \(O_\epsilon(X^{1/2+\epsilon})\).

## A quantitative obstruction if the target is false

For *any* off-line zero \(\rho=\beta+i\gamma\) on the right (\(\gamma\ne0\)), let \(m=\operatorname{ord}_\rho A\), and \(L_\rho=\lim_{s\to\rho} (s-\rho)^m W(s)E(s)\ne0\). Then
\[
\limsup_{X\to\infty}\frac{S_{\rm e}(X)}{X^\beta(\log X)^{m-1}}
 \ge \frac{|L_\rho|}{(m-1)!},
\qquad
\liminf_{X\to\infty}\frac{S_{\rm e}(X)}{X^\beta(\log X)^{m-1}}
 \le -\frac{|L_\rho|}{(m-1)!}.
\]
This does not require the existence of a rightmost zero. If, for example, a constant \(C\) is an eventual lower budget at this scale, apply Landau to \(g(X)=S_{\rm e}(X)+CX^\beta(\log X)^{m-1}\) above a large cutoff. It then converges throughout \(\Re s>\beta\); if there was a pole farther to the right the budget already fails. Nonnegativity gives \(|\widehat g(\sigma+i\gamma)|\le\widehat g(\sigma)\). Multiply by \((\sigma-\beta)^m\) and let \(\sigma\downarrow\beta\). On the left only the pole of \(WE\) survives, giving \(|L_\rho|\); on the right \(WE\) is analytic at \(\beta\) and the compensating term gives \(C(m-1)!\). Apply the same argument to \(-S_{\rm e}\). The two ports therefore have opposite leading imbalance, and exponentially shortening the fixed shell by choosing a smaller \(h>0\) does not remove it.

## Arithmetic interpretation and limitation

Think of the even/odd ports as routing an input by the parity of the number of independent factors, not by a quadratic character of the integer. All the unmarked lattice estimates see the **sum** of the ports. Their **difference** is the exact inverse packet \(H_-/A\). The new one-sided target asks only for lower control of one port on composites. It does not follow from a finer estimate on the sum, from the \(25/24\) shape alone, from removing finitely many bad primes, or from the spectral positivity certificate at a fixed support diameter. The outstanding arithmetic task is to estimate parity-restricted cubic norm counts jointly across prime factors; the formal parity split by itself supplies no such estimate.
