# Under Dirichlet GRH, an Artin query only pays for the cyclic subgroup's index

**CONDITIONAL on Dirichlet GRH.** Let \(K\subseteq\mathbf Q(\zeta_q)\) be a finite abelian Galois extension of \(\mathbf Q\), with \(G=\operatorname{Gal}(K/\mathbf Q)\). For a cyclic subgroup \(C\subseteq G\) of order \(n\), write \(I=[G:C]\). There is a prime \(p\nmid q\) with \(\langle\operatorname{Frob}_p\rangle=C\) and
\[
                 p\ll I^2\,4^{\omega(n)}\,\log^2(2q),
\]
with an absolute implied constant. More strongly, every dyadic interval \((x/2,x)\) contains such a prime once \(x\) exceeds an absolute constant times this bound. The GRH assumption is just for primitive Dirichlet characters inducing the characters of \(G\), including the zeta function. No nonabelian Artin holomorphy hypothesis enters.

This supplies an arithmetic cost for the [maximal-cyclic polynomial-query budget](artin_cyclic_query_optimal_all_finite_p_groups_20261210.md) in an abelian realization. It is not an iid sampling law, and does not estimate the least prime in a *specified* generator class.

## The exact Fourier cost of asking for any generator

Let \(f(g)=1\) when \(g\) generates \(C\) and zero otherwise. Its density is \(\mu=\varphi(n)/|G|\). Normalize Fourier coefficients by \(|G|^{-1}\). If \(\chi\) restricts on a chosen generator of \(C\) to \(e(k/n)\), then \(\widehat f(\chi)=c_n(k)/|G|\), with \(c_n\) the Ramanujan sum (the sign convention is immaterial). Each character of \(C\) has exactly \(I\) extensions to \(G\), so
\[
 \sum_{\chi\in\widehat G}|\widehat f(\chi)|
 =\frac1n\sum_{k\bmod n}|c_n(k)|
 =\frac{2^{\omega(n)}\varphi(n)}n.
\]
For the last identity use multiplicativity and the prime-power case: modulo \(p^j\) the sum is zero except at multiples of \(p^{j-1}\); the zero class contributes \(\varphi(p^j)\), and the other \(p-1\) contributing classes together contribute the same absolute mass. Thus the ratio of Fourier error budget to main density is exactly \(2^{\omega(n)}I\), not \(|G|\).

## A smoothed Dirichlet explicit formula

Take an absolute fixed nonnegative smooth bump \(w\), supported in \((1/2,1)\) and with integral \(c_w>0\). For any lifted character \(\chi\bmod q\) the smoothed explicit formula under GRH gives
\[
 \sum_m \Lambda(m)\chi(m)w(m/x)
     =\mathbf1_{\chi=1}c_w x+O_w\big(\sqrt x\,\log(2q)\big).
\]
This is the smooth-weight form of the [Bach–Sorenson explicit-formula method](https://www.ams.org/mcom/1996-65-216/S0025-5718-96-00763-6/S0025-5718-96-00763-6.pdf): for the primitive inducing character insert the Mellin transform of \(w\) in the contour integral of \(-L'/L\). The pole at one gives the main term. Rapid vertical decay, together with the \(O(\log(2q(|T|+2)))\) unit-interval zero count, bounds the sum of the absolute Mellin weights at zeros by \(O_w(\log(2q))\), and GRH supplies their factor \(\sqrt{x}\). The trivial zero and a remaining contour to the left of zero are smaller. For an imprimitive lift, deleted prime powers come from primes dividing \(q\); at most a bounded number of powers of each such prime lie in the support, so their cost is \(O_w(\log(2q))\).

Fourier expand \(f\) on the images of residues in \(G\), and restrict throughout to integers coprime to \(q\). The main term is \(c_w\mu x\); the error is at most a constant times the Fourier norm above times \(\sqrt x\log(2q)\). The total contribution of higher prime powers is \(O_w(\sqrt x)\): squares by the elementary Chebyshev bound, and powers of exponent at least three by \(O(x^{1/3}\log x)\). Since the Fourier norm is at least \(\|f\|_\infty=1\), this subtraction fits inside the same error budget. The main term strictly dominates once \(\sqrt x\) exceeds a constant times \(2^{\omega(n)}I\log(2q)\), proving the claimed prime bound.

## Consequences for the marked queries

Query every maximal cyclic subgroup with the polynomial marks at a prime found in one common dyadic interval, using the worst bound over those subgroups. The returned primes are distinct automatically, since one prime generates only one subgroup. For a cyclic group of prime-power order the single full cyclic query can therefore be carried by a prime of size \(O(\log^2(2q))\) under Dirichlet GRH. For an elementary abelian group no such large subgroup is available, and the index term recovers the much larger uniform bound. This contrast comes from aggregating the entire generator orbit before applying the explicit formula.
