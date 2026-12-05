# Dyadic twin gate, the octavian norm, and odd-zeta Hankel matrices

## Three distinct first rungs

Treat 2 as a proposed **midpoint**, not as a flank: the three rungs are
\(2:(1,3)\), \(4:(3,5)\), \(8:(7,9)\), hence unit / twins / square. This usage does not deny that 2 itself is prime. The [dyadic classification](https://github.com/eliottcassidy2000/math/commit/7a35dee6c01f8db6c2c417d0c79fa2727ec75947) shows that 4 alone is a twin midpoint on all dyadic rungs, and 8 alone has a proper-power flank. In a different category the same dimensions \(2,4,8\) support the complex numbers, quaternions, and octonions. Octonion basis labels are the binary cube \(\mathbb F_2^3\); the zero label is the identity and nonzero labels are seven imaginary directions, with the Fano lines specifying quaternion triples. This is an identification of state counts, not a deduction of the twin-prime sieve from the multiplication law. See [Baez](https://arxiv.org/abs/math/0105155).

The old [11-base-3 Wieferich entry](https://github.com/eliottcassidy2000/math/commit/aa606eed5a124c8e261610cd1f3aeb37835e5d17) yields a second consecutive square flap \(3^5-1=2\cdot11^2\). The consecutive powers \(8,9\) are not repeated: the factor 2 is indispensable. For every positive \(m\), LTE gives \(v_{11}(3^{5m}-1)=2+v_{11}(m)\); base-3 order stays 5 at 11 and 121. By contrast the Fibonacci matrix has \(Q^{10}-I=\left(\begin{smallmatrix}88&55\\55&33\end{smallmatrix}\right)\), so its order grows \(10\to110\): the first order is 10, and modulo \(121\) the nonzero linear correction has order 11. This cleanly separates two local clocks on precisely the same address.

## From the Gaussian height series to the octavian norm series

The [Pythagorean height series](https://github.com/eliottcassidy2000/math/commit/899e17e9d34d652d6cd4f0cf8c1e0130806c6066) uses the Gaussian norm and its Dirichlet beta factor. For the octavian order, use squared lengths \(N\) so the smallest nonzero norm is 1. The additive lattice is \(E_8/\sqrt{2}\), with theta coefficients \(r(n)=240\sigma_3(n)\) ([octavian lattice](https://math.ucr.edu/home/baez/octonions/integers/integers_10.html), [theta formula](https://d-nb.info/1315057867/34#page=27)). The arithmetic factor paired with \(\zeta(s)\) is now \(\zeta(s-3)\), by summing over the divisor and quotient. There is no need to assert unique nonassociative factorization. For finite prime set P, define
\[
S_P(s)=\frac1{240}\sum_{\substack{x\ne0\\p\nmid N(x)\ \forall p\in P}}N(x)^{-s}
=\zeta(s)\zeta(s-3)\prod_{p\in P}(1-p^{-s})(1-p^{3-s}),\quad s>4 .
\]
Thus after division by \(\pi^{s-3}\), when \(s=5,7,9,\ldots\) this is a nonzero rational multiple of the single \(\zeta(s)\), even for \(P=\{2,3,11\}\). At 5 and the empty wheel, \(6 S_\varnothing(5)/\pi^2=\zeta(5)\). Filtering a fixed finite prime set cannot change the rational span.

## What this contributes to the Hankel route

Put \(m_j=S_P(5+2j)\). These are positive moments at \(t_n=n^{-2}\) with weights \(w_n=\sigma_3(n)n^{-5}\), for \(n\) avoiding P. For \(h\ge1\), Cauchy–Binet (first truncate then pass to the limit) gives
\[
D_h=\det[m_{i+j}]_{0\le i,j<h}
=\sum_{n_1<\cdots<n_h}\prod_i w_{n_i}\prod_{i<j}(t_{n_i}-t_{n_j})^2>0.
\]
After extracting \(\pi^{2h^2}\), its entries for the remaining determinant are rational multiples of \(\zeta(5+2(i+j))\).

An exact shared leading asymptotic for *every fixed wheel* is
\[
\log D_h=-2h^2\log h+O_P(h^2).
\]
Upper bound: \(t_{n_i}-t_{n_j}\le i^{-2}\) and the weight-product sum is at most \((\sum w_n)^h/h!\). This supplies \(-4\sum_i(h-i)\log i=-2h^2\log h+O(h^2)\). For the lower bound choose only the first \(h\) surviving integers, all at most \(C_P h\) since the progression \(1\bmod\prod P\) survives. We have \(w_{n_i}\ge(C_P h)^{-5}\), and by the mean-value theorem \(t_{n_i}-t_{n_j}\ge 2(j-i)/(C_P h)^3\). The sum \(\sum_{i<j}\log(j-i)=\tfrac12 h^2\log h+O(h^2)\) gives the matching lower bound. The same leading rate survives the \(\pi\) normalization. So this wheel can change the next-order energy but cannot buy a new leading archimedean gain.

This updates the [September repository audit](https://github.com/eliottcassidy2000/math/commit/8140c2fe297460caf091e106f25bcce0230b8121), which had identified a positive moment and left the arithmetic normalization of Fauzan's construction unchecked. See the [Isabelle Archive of Formal Proofs verification](https://isa-afp.org/entries/Zeta_5_Irrational.html). Fauzan's Hankel determinants are polynomials in **one** unknown, with a proven arithmetic normalization; ours are explicit positive determinants involving a **sequence** of odds. A finite norm wheel also supplies neither denominator control nor elimination of other odd values. The meaningful transfer question is whether an octavian congruence construction can produce the single-unknown arithmetic normalization, not whether geometric positivity can be proved again.
