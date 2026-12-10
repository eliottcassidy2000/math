# The Pollock quadratic Dirichlet factor has true integer-direction moments

Write \(S=\sum a_i\), \(N=(S^3-\sum a_i^3)/3\), and \(\Delta=-NS\prod a_i\) for positive primitive canonical directions. Let
\[
L_{\rm P}(a)=\prod_{p\ {\rm odd}}(1-(\Delta\mid p)/p)^{-1},
\]
where the symbol is zero at **every** prime dividing \(\Delta\), including imprimitive primes. This is the odd part of the imprimitive Dirichlet factor, a natural choice in [the real/arithmetic envelope](https://github.com/eliottcassidy2000/math/commit/1a6a24d57233f3b85976f475e95f49c2e1e461e9).

For every fixed positive integer \(r\), the true height average with [Weil's real weight](https://github.com/eliottcassidy2000/math/commit/0cbff8c98e26e904d973b62d5b88f47af4f9d86a) satisfies
\[
\frac{\sum_{\gcd(a)=1,\ S\le R}\mathcal I_a(R/S)L_{\rm P}(a)^r}
     {\sum_{\gcd(a)=1,\ S\le R}\mathcal I_a(R/S)}
\ \longrightarrow\
\prod_{p\ {\rm odd}}\mathbb E_p\left[(1-(\Delta\mid p)/p)^{-r}\right].
\]
Here \(\mathbb E_p\) is Haar on primitive vectors mod \(p\), with the real-weight tilt \(g_0\) at \(p=5\). This treats the Dirichlet factor itself, not its joint law with the normalized bad-prime product or the off-diagonal integer counting error. [Lagrange's independent exceptional-divisor moments](https://github.com/eliottcassidy2000/math/commit/127513197a54e6f6cc0d33aad02625c4ef879390) handle a different factor.

## Pulling back the exceptional characters

A uniform square-class multiplicity bound is enough. For any negative fundamental discriminant \(D\), the number of positive vectors \(a_i\le Z\) giving its field is
\[
O_\epsilon(Z^{7/2+\epsilon}).
\]
Fix the first three coordinates; put \(B=a_1+a_2+a_3,\ C=(B^3-\sum_{i\le3}a_i^3)/3>0,\ z=a_4\). The discriminant factors exactly as
\[
\Delta=-a_1a_2a_3\,z(z+B)\bigl(Bz(z+B)+C\bigr).
\]
If it has square class \(D\), every prime in the squarefree part of \(z\) must divide \(D a_1a_2a_3 B C\): otherwise its odd valuation in \(z\) has nothing to cancel in the other factors. That integer has polynomial height in \(Z\) whenever a vector of this class exists. Its squarefree divisors number \(O_\epsilon(Z^\epsilon)\), each admitting at most \(Z^{1/2}\) choices of \(z\). This elementary argument avoids needing a generic bound on integral points of a quartic.

Take \(Q=C_1Z^8\) large enough to bound the primitive character conductors. Use the first estimate of [Granville–Soundararajan, Proposition 2.2](https://arxiv.org/pdf/math/0206031#page=7) with \(A=128,\ y=(\log Q)^{2048}\). At most \(Q^{2/128}=O(Z^{1/8})\) primitive characters are exceptional; all others have a relative \(o(1)\) approximation to their \(L(1)\) by the product through \(y\). The pullback exceptions number \(O_\epsilon(Z^{29/8+\epsilon})\), less than the size of any positive box with side lengths between \(Z^{19/20}\) and \(Z\). They can be discarded for every fixed moment, since \(L_{\rm P}(a)\ll_\epsilon\log(2Z)\) up to a harmless extra log-log factor: the primitive \(L(1)\ll\log(2Q)\) by character periodicity, and deleted Euler factors cost at most \(\prod_{p\mid\Delta}(1+1/p)\ll\log\log(3Z)\). For the nonexceptional directions, converting the truncated primitive product into the truncated imprimitive odd product changes the comparison only by \(1+o(1)\) from primes \(p>y\) dividing \(\Delta\), since \(\sum_{p>y,p\mid\Delta}p^{-1}\ll\log Z/(y\log y)\). Remove the factor at 2 on both sides.

## Averaging short products on the actual parameter vectors

For \(r\) fixed, expand the \(r\)-th power of the truncated product as
\[
\sum_{\substack{n\ge1,\ n\ {\rm odd}\\P^+(n)\le y}}
       \frac{d_r(n)}n\prod_{p^e\parallel n}(\Delta\mid p)^e .
\]
The tail \(n>Z^{1/10}\) is uniformly \(o(1)\): Rankin with \(\alpha=1/\log y\) bounds it by \(Z^{-\alpha/10}\prod_{p\le y}(1-p^{-1+\alpha})^{-r}\), whose product is at most a fixed power of \(\log y\). Each retained summand is periodic with period \(\operatorname{rad}(n)\le Z^{1/10}\).

For positive boxes with all side lengths \(\ge Z^{19/20}\), the complete residue-class average can be used with relative absolute error \(O(n/Z^{19/20})\) in each bounded summand, by counting whole residue blocks and their boundary. The total Dirichlet weight is at most a fixed power of \(\log y\), so inclusion of the short summation poses no loss. This unweighted upper bound does not need primitivity. For the actual primitive weighted convergence, first take a smooth weight in a compact part of the positive four-dimensional scale region. Enforce primitivity by Möbius inversion, dropping divisors \(d>Z^{1/10}\) at cost \(O(Z^{4-3/10})\) before normalization (and at most polylogarithmic Dirichlet weight). For smaller \(d\), complete periods have modulus dividing \(5dn\); the usual Riemann sum error relative to the lattice of vectors divisible by \(d\) is \(O_w(dn/Z)\), summable against \(d^{-4}\). The factor at 5 is included in the residue count. This gives the claimed primitive local average for each retained character term.

Indeed, away from 2 and 5 every odd exponent at \(p\) has expectation \(O(p^{-1/2})\) by the [complete quartic character estimate for this family](https://github.com/eliottcassidy2000/math/commit/0cbff8c98e26e904d973b62d5b88f47af4f9d86a); every even exponent has expectation at most 1 in absolute value. The infinite series of absolute averaged terms is bounded by a product of \(1+O_r(p^{-3/2}+p^{-2})\). This justifies dominated convergence and gives the stated Euler product. The single tilted prime poses no convergence problem.

To remove the compact truncation, take dyadic shells \(S\asymp Z\), sort side scales \(A_1\asymp Z\ge A_2\ge A_3\ge A_4\), and use the real-weight bound \(O(R^2 A_1^{-3/2}\sqrt{A_2/\prod A_i})\). Where \(A_4\ge Z^{19/20}\), the uniform box moment already proved is \(O_r(\prod A_i)\); summing smaller boxes at \(A_4\le\delta Z\) then gives \(O_r(R^2 Z\sqrt\delta)\). On \(A_4<Z^{19/20}\), the pointwise polylogarithmic bound gives \(O_r(R^2Z^{1-1/40}\log^{O_r(1)}(2Z))=o(R^2Z)\), by the same geometric summation. Radial shells \(Z\le\delta R\) cost \(O_r(\delta R^3)+o(R^3)\). Hence the weighted approximation extends to the actual real envelope.

This removes the logarithmic loss for the \(L\)-factor individually; it is unconditional and uses height limits on integer directions, not a model with independent primes assumed from the start. The normalized residual bad-prime factors remain to be treated jointly. The uniform off-diagonal integer error remains open even if every arithmetic main-term factor is averaged.

## Jointly with the exceptional divisor

The same argument works with any fixed bounded function of finitely many \(p\)-adic residue digits inserted: add its modulus to the completed residue count. In particular, for each fixed prime truncation \(L_Y\), the mixed moments \(\mathbb E[L_{\rm P}L_Y]\) converge to those of the joint independent-prime model. Together with the first two unconditional moments, this shows the fixed-prime approximations converge to \(L_{\rm P}\) in limiting \(L^2\) as \(Y\to\infty\). It proves joint weak convergence of \(L_{\rm P}\) and Lagrange's \(C(a)\) by approximating both by finite cylinder functions (truncate depths as well as the prime set for \(C\)). The same local vector determines both factors at each prime; the two factors should **not** be made independent. For any fixed \(0\le q<6/5\) and nonnegative integer \(r\), the mixed moment of \(C(a)^qL_{\rm P}(a)^r\) also converges to the corresponding joint Euler product. Indeed Hölder with a slightly larger \(C\)-exponent still below \(6/5\), and a sufficiently high fixed \(L\)-moment, gives uniform integrability of the mixed weight. This does not cover the remaining normalized bad-prime multipliers.

Three fresh archive draws: [April's tournament frustration propagation](https://github.com/eliottcassidy2000/math/commit/b8ba82b1602f337a6cfd56c48efa729369de141d) suggested separating the main bulk from the two new interaction channels; [August's fixed-fifty threshold audit](https://github.com/eliottcassidy2000/math/commit/7e0d902130176fc86972e47e151ff66ea0e8796e) suggested proving an exceptional-fiber multiplicity bound before using an outside exceptional-family theorem; [November's elliptic point tournament orbit split](https://github.com/eliottcassidy2000/math/commit/2a344202971adb044e95654975fba542114fc86e) suggested carrying the primitive versus imprimitive readout, rather than treating a common label as the same character.
