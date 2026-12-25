# Minimal one-return frequency witness: prime menu and polynomial height

The [Plasma inverse-frequency chapter](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p04_backward_tree/inverse_frequencies.tex) detects whether a positive odd unit \(v>1\) reaches one from a Bohr coefficient paired with
\[
u_b=4^b v+(4^b-1)/3,\qquad \gcd(u_b,3v)=1 .
\]
The illustrative totient choice of \(b\) is not needed. The *least* permissible \(b\) has an exact prime menu and yields a witness of polynomial height.

**Menu.** If \(v=1\bmod3\), \(b=1\) is permissible: \(u_1=4v+1\). If \(v=2\bmod3\), the menu for the minimum is
\[
2,3,5,11,17,\ldots
  \quad \text{(the prime 3 and primes congruent to 2 modulo 3)}.
\]
Indeed \(u_b\equiv v+b\bmod3\), so the allowed exponents are \(b=0,2\bmod3\). For any prime \(p\mid v\), \(p>3\), and \(p\mid u_b\) exactly when \(4^b=1\bmod p\). If a composite \(b\) is allowed, it has an allowed prime divisor: use 3 when \(3\mid b\), otherwise at least one prime factor must be 2 modulo 3. That divisor \(a\) is itself permissible, because \(4^a-1\) divides \(4^b-1\). It is strictly smaller. Each prime divisor of \(v\) can block at most one candidate from the resulting menu, namely its multiplicative order of four if that order is in the menu. So the first \(\omega(v)+1\) entries always suffice.

**Height.** If all prime candidates \(\ell\le t\), \(\ell=2\bmod3\), are blocked, give each a distinct prime divisor \(p_\ell\) of \(v\). Its order is \(\ell\), so \(p_\ell\ge\ell+1\). Therefore
\[
\log v\ge\sum_{\ell\le t,\ \ell=2\bmod3}\log\ell=(1/2+o(1))t
\]
by the prime number theorem in arithmetic progressions for modulus three (see, e.g., the [fixed-modulus notes](https://www.math.tau.ac.il/~rudnick/courses/sieves2015/fixed%20progressions.pdf)). Taking \(t=(2+\epsilon)\log v\) shows \(b_{\min}\le(2+o(1))\log v\), and thus
\[
u_{b_{\min}}\le v^{1+2\log4+o(1)}.
\]
The physical sibling is only polynomial in the seed. Its frequency \(\xi=\log(u_b/v)-2b\log2=\log(1+(1-4^{-b})/(3v))\) remains of order \(1/v\). The unnormalized gap between the two recovery bands is \(2/(3u_bv)\), at least \(v^{-2-2\log4-o(1)}\) up to an absolute factor. Neither this height control nor this band separation bounds the date of stabilization or controls the constants of finite-window Fourier estimation as \(v\) varies.

**Exact menu frequencies.** Work within odd seeds \(v=2\bmod3\), and let \(P_\ell\) be the set of primes other than 3 dividing \(4^\ell-1\). For distinct prime \(\ell\) these sets are disjoint: their members have their named order \(\ell\), not order one. In each fixed finite menu the blocking indicators therefore have independent natural densities, by CRT, with blocking probability \(q_\ell=1-\prod_{p\in P_\ell}(1-1/p)\). In particular
\[
\operatorname{dens}(b_{\min}>t)=\prod_{\ell\le t,\ \ell\ {\rm in\ menu}} q_\ell.
\]
The first three menus have blocker sets \(\{5\},\{7\},\{11,31\}\); the density requiring \(b>5\) is \(41/11935\). Thus just three exponent tests suffice for over \(99.65\%\) of the odd seeds on the expensive rail, in natural density. This is a start-label statistic, not a density of convergent orbits.
