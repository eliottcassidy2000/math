# A quarter-power fifth ramp on many caps by the dimension-one sieve

The [polynomial fifth-tail construction](https://github.com/eliottcassidy2000/abstract-structures/blob/2fa4809f888a2bff5fafa9d37de32e87f37fdf30/cards/marked-ray-escape/gilbreath-polynomial-fifth-tail-by-collision-sieve.md) uses a bounded-dimensional sieve on the new opposed collision. Keeping exactly its inert-prime roots makes the sieve **dimension one**, rather than using the worst local root count four at every prime.

**Result.** For every fixed \(0<\epsilon<1/4\), every sufficiently large dyadic cap interval [X,2X] has \(\gg_\epsilon\sqrt X/\log X\) distinct admissible caps with cold delay at least \(2B+c_\epsilon B^{1/4-\epsilon}\), followed by a first hot half-difference of residue 1 mod 3. The best represented exponent here is \(1/4-\epsilon\), not an all-prime-run occurrence theorem.

Use \(b=2s^2-s+1\) and the inert-free Gaussian norm identity from the [quadratic-spacing construction](https://github.com/eliottcassidy2000/math/blob/e3bfa0a03f7e361b59dd101786c0f2062b13d2a2/research/gilbreath_fifth_ramp_logarithmic_bonus_quadratic_spacing_20261214.md). The only new opposed inert collision outside finitely many primes is
\[
(4s^2-2s-1)(4s^2-2s+5)=0\pmod p.
\]
The factors differ by 6, so for \(p>5\) their root sets are disjoint. At an inert prime \(p\equiv3\bmod4\), outside \(p=19\), the forbidden-class count is \(2+\chi_5(p)+\chi_{-19}(p)\); at a split prime it is zero. Thus with fixed small exclusions
\[
\rho(p)=\tfrac12(1-\chi_{-4}(p))(2+\chi_5(p)+\chi_{-19}(p)).
\]
All characters other than the constant term in this expansion are nonprincipal modulo 380. Consequently the [fixed-modulus prime number theorem](https://www.cambridge.org/core/journals/canadian-journal-of-mathematics/article/an-elementary-proof-of-the-primenumber-theorem-for-arithmetic-progressions/4777B9A63C6938A14FA318C1BB593CE4) and partial summation give the dimension-one product condition
\[
\prod_{u\le p<v}(1-\rho(p)/p)^{-1}\le
\frac{\log v}{\log u}\bigl(1+O(1/\log u)\bigr),\qquad
\prod_{p<z}(1-\rho(p)/p)\asymp 1/\log z .
\]

Lock the primes through a sufficiently large **fixed** \(K_0\) by taking \(s=M_0k\), with \(M_0\) their odd primorial. Put \(T=\sqrt X\). Choose an interval of integers k of length \(\asymp T\) on which the strictly increasing \(B=4s^2-2s+2\) lies in [X,2X]. Over that interval CRT supplies \(L\rho(d)/d+O(\rho(d))\) at any squarefree divisor d composed of unlocked primes; \(L\asymp T\) is the interval length and multiplication by \(M_0\) is invertible locally. Sieve to \(z=T^{1/2-2\epsilon}\) at level \(D=T/\log^8T\). The [Rosser–Iwaniec linear sieve lower bound](https://www.impan.pl/shop/publication/transaction/download/product/82961#page=6) has a positive lower function because \(\log D/\log z\) is bounded away from two on the right. Its total remainder is \(O(\sum_{d<D}\rho(d))=O(D\log^3D)\), since \(\rho(d)\le 4^{\omega(d)}\le d_4(d)\) on squarefree d. Thus \(\gg_\epsilon T/\log T\) different k survive.

Take \(w\equiv1\bmod3\) with \(w=z/64-O(1)\). After the two mountains append the fifth rising chart through w, then the hot half-gap \(2w+3\). At primes up to \(K_0\) the whole extra tail remains inside the old rising covering set by the terminal-skip identity. From \(K_0\) to z the sieve prevents an opposed coincidence at inert p, so the complete five-chart character expansion leaves a hole (even on the enlarged covering sets). At p>z the four old charts leave more than \(w+1\) holes, by the uniform four-chart bound, and there are at most \(w+1\) new offsets. This last step could also use the [thin-root analysis](https://github.com/eliottcassidy2000/math/blob/3df01d39a619f51409d95514061efa09b1c94f47/research/gilbreath_fifth_ramp_thin_root_discriminant_log_bonus_20261214.md) to improve the constant but not the sieve exponent. The full cap is respected at large X, and the cold count \(2B+w-5\) has the asserted excess.
