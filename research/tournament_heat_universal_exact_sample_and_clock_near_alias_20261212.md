# A universal exact heat sample, and why it has no uniform tolerance

**Proved, for the reduced square-port heat signatures.** Every algebraic nome \(s\) with \(0<s<1\) gives an injective exact unshifted sample on all finite reduced signatures, with no upper bound on their conductors, weights or growing lcm. For example the **same** critical time
\[
 t_*=\frac{3\log 2}{2\pi^2}
\]
works for all of them, where \(s=\exp(-2\pi^2 t/3)\). In fact the difference of any two distinct such exact values is transcendental. This is not a precision statement: every signature has distinct compatible signatures arbitrarily close to it at any finite collection of positive times, realized by a single added large block. The first-order perturbation is an explicit shift of the clock.

This complements the [first-shell inverse](https://github.com/eliottcassidy2000/math/blob/230a9649d24fe98c75bd501ce3d247e58c77da8e/05-knowledge/results/heraclitus_tournament_heat_first_shell_lehmer_inverse_20261212.md), [elementary primitive-prime inverse](https://github.com/eliottcassidy2000/math/blob/c1245540a4bab6c155d0f02a2d90f581750c1e94/05-knowledge/results/cauchy_elementary_heat_shell_primitive_prime_inverse_20261212.md), and [late-time norm separation under a budget](https://github.com/eliottcassidy2000/math/blob/44fa24423515310790793b24f7e61db03e5afa55/05-knowledge/results/ramanujan_fixed_heat_first_shell_and_uniform_time_20261212.md). It does not recover the unreduced inputs hidden by genuine aliases.

## 1. The exact heat values are values of weight-one forms

In the [square-port limit law](https://github.com/eliottcassidy2000/math/blob/66822edf4b5a9f259ebd70d1fadb794969f79047/05-knowledge/results/ramanujan_sparse_tournament_heat_mark_inverse_20261212.md), write \(c=2\pi^2/3\) and
\[
 R(t)=\sum_{(x,y)\in\mathbb Z^2} H(x,y)e^{-ct(x^2+y^2)}.
\]
Here \(H\) is zero off the surviving lattice \(G\mathbb Z^2\) and on that lattice is a finite product of powers of
\[
 F(ax/d,ay/d)=\frac{1+\cos(2\pi ax/d)+\cos(2\pi ay/d)}3 .
\]
Thus \(H\) is periodic on a finite square residue grid and has algebraic values. The same is true for a rational spatial translation, which multiplies \(H\) by a periodic root-of-unity factor.

More generally let \(H_1,\ldots,H_j\) be any such periodic algebraic weights and form an algebraic linear combination of their heat series. Choose a common period \(L\). Put \(q=e^{2\pi i z}\), \(z\in\mathbb H\). Each residue class \(r+L\mathbb Z^2\) contributes the theta component
\[
 \sum_{v\in r+L\mathbb Z^2}q^{v\cdot v}.
\]
It is a component of the vector theta series of the even positive-definite lattice \(L\mathbb Z^2\) with bilinear form \(2v\cdot w\): indeed every integral \(r\) belongs to its dual lattice. By the [theta/Weil transformation for even lattices of even rank](https://academic.oup.com/imrn/article-abstract/2009/8/1488/895511), these components have weight one and are scalar modular forms on a common principal congruence subgroup. Their transforms at all cusps have algebraic Fourier coefficients: the standard \(S,T\) matrices are finite Fourier matrices and roots of unity over \(\overline{\mathbb Q}\), acting on theta components with integral coefficients. Consequently their linear combination \(f\) is a weight-one modular form with that algebraic cusp-expansion property. This step uses no bound on \(L\).

## 2. Nonzero algebraic combinations are transcendental at algebraic nomes

For \(f\) not identically zero, put \(g=f^{12}/\Delta\), a weight-zero modular function on the same subgroup. Here \(\Delta\) has no zeros in \(\mathbb H\). Take the product polynomial of \(g|_0\gamma\) over the finitely many cosets of the subgroup in the full modular group (one may adjoin \(-I\) for weight zero). Its coefficients are full modular functions holomorphic away from the cusp, so are polynomials in \(j\). They have algebraic coefficients: their cusp expansions come from the algebraic theta expansions, and comparison of principal parts with \(j=q^{-1}+744+\cdots\) removes each power successively. Its constant coefficient is a **nonzero** polynomial in \(j\), since every translated factor is a nonzero function.

At any \(z_0\) with algebraic \(q_0=e^{2\pi i z_0}\) and \(0<|q_0|<1\), [Nesterenko, Corollary 2](https://www.mathnet.ru/php/archive.phtml?jrnid=sm&option_lang=eng&paperid=158&wshow=paper) gives algebraic independence of \(E_4(z_0)\) and \(E_6(z_0)\) over \(\overline{\mathbb Q}\). The equations
\[
 E_4^3=j\Delta,\qquad E_6^2=(j-1728)\Delta
\]
imply that \(j(z_0)\) and \(\Delta(z_0)\) are algebraically independent. Therefore the constant coefficient of the product polynomial does not vanish at \(j(z_0)\), so \(g(z_0)\) is **nonzero** and is algebraic over \(\overline{\mathbb Q}(j(z_0))\). If \(f(z_0)\) were algebraic, the relation \(\Delta(z_0)=f(z_0)^{12}/g(z_0)\) would contradict the same independence. This proves
\[
 \boxed{f\not\equiv0\ \Longrightarrow\ f(z_0)\text{ is transcendental}.}
\]

Apply this to the difference of two heat series. The paired first-shell inverse says that two different reduced signatures give different series. Thus they give different, indeed transcendental-gap, samples at **every** algebraic \(s\in(0,1)\). Selecting \(s=1/2\) gives the announced time. We use exact equality of real numbers, not a decision procedure with finite-precision inputs. Recovering an arbitrary unknown signature from finite approximations is not implied.

## 3. Compatible arbitrarily close alternatives at every signature

Fix a signature realized with odd lcm \(D\), growing filter \(G\), and bit-depth phase \(r\equiv r_0\pmod h\) with \(h\) the order of 2 modulo \(D\) (use \(h=1\) if \(D=1\)). Choose arbitrarily large \(M\equiv1\pmod h\) and set \(d=2^M-1\). Then \(\gcd(d,D)=1\) since \(d\equiv1\pmod D\), and \(\gcd(M,h)=1\). Choose the new bit-depth subsequence satisfying both \(r\equiv r_0\bmod h\) and \(r\equiv0\bmod M\). This retains the old phase and gives new inverse phase \(1\bmod d\). Add one **fixed** \(d\)-block, leaving \(G\) unchanged. Its reduced conductor is genuinely new, since \(\gcd(d,G)=1\) and \(d\) is larger than the old conductors.

Write \(R_d(t)\) for the new profile. It multiplies the old weight by \(F(x/d,y/d)^d\). Because \(|F|\le1\), telescoping and \(1-\cos u\le u^2/2\) give
\[
 |1-F(x/d,y/d)^d|\le d|1-F(x/d,y/d)|\le \frac{c(x^2+y^2)}d .
\]
The summable bound against the Gaussian makes \(R_d\to R\) at rate \(O(1/d)\) uniformly on compact sets of positive critical times, even at the exact universal sample. On each fixed mode the quadratic expansion gives
\[
 d\big(F(x/d,y/d)^d-1\big)\longrightarrow -c(x^2+y^2).
\]
Dominated convergence (also uniform on such compact sets) yields
\[
 d(R_d(t)-R(t))\longrightarrow R'(t),\qquad
 R_d(t)=R(t+1/d)+o(1/d).
\]
A single large fixed block at its phase one thus acts, to first order, like a small *time shift*. This supplements the [finite-budget packing obstruction](https://github.com/eliottcassidy2000/math/commit/e68bc3fd9a0b18d4a364cff60ec8a4830570a629): at unbounded budget no point of the signature family is isolated by a positive tolerance at any finite set of sample times, even allowing time derivatives (the same Gaussian domination holds after differentiation). It is compatible with the exact injectivity above and with the stronger separation available when a finite budget is known. The measurement is a limit-law identity, not a global comparison of tournament charts across primes.
