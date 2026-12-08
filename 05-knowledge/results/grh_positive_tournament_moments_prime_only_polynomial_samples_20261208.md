# From radial amnesia to a positive tournament moment test for GRH

This follows the supplied three-page *Generalizing the Generalized Riemann Hypothesis*, the archive's [fixed-height tournament-gain encoding](automorphic_grh_tournament_chern_20261202/README.md), [physical one-arc gain compiler](path_cycle_arc_gain_spectra_20261202/README.md), and [fourth-power sampling analysis](fourth_power_sampling_and_counterexamples_20261203/README.md). This proves equivalences and a prime-side reduction, not an independent GRH proof. The Dirichlet statements in the cited [Alpöge Lean archive](https://github.com/lsernau/grh-lean/blob/main/grh/README.md) include LFunction_ne_zero_of_half_lt_re; see [Jaswal's guide](https://manvirjaswal.github.io/papers/rh-dirichlet-after-alpoge/) and the [Lean/Mathlib verification statement for RH](https://leanprover-community.github.io/blog/posts/riemann-hypothesis/). I did not recompile that archive. Those assertions are different in scope from arbitrary automorphic GRH.

## What the supplied PDF proves

Its mirror is \(\rho\mapsto1-\bar\rho\). The product of \(x^\rho\) and the conjugate mirrored phase is \(x\) regardless of the real part. The self-product \(|x^\rho|^2=x\) holds precisely on the critical line. For finite histories those multiply, and length one already recovers the zero-by-zero assertion. The paper does not deduce nonvanishing from the unconditional mirror identity; Theorem 2 imports it. The bridge sought here is a test built **from Euler data without a zero list**, whose positivity or boundedness enforces the self-product condition.

## A choice of weights that makes the moments positive on the line

Take a primitive Dirichlet completion \(F\), pole-cleared (\(\xi\) for zeta); \(g=F'/F\). The argument of this section also applies to an entire order-one completion with zeros in the critical strip, the reflected-zero functional equation and the usual convergence of the squared-inverse zero sum. Set \(A=a>1\), \(B=1-a\), \(d=A-B\), and fix these for every index:
\[
s(z)=\frac{A-Bz}{1-z},\qquad
w_\rho=\frac{\rho-B}{\rho-A},\qquad
c_\rho=-\frac{m_\rho}{(\rho-A)(\rho-B)} .
\]
Here \(m_\rho\) is multiplicity. Crucially \(\Re c_\rho>0\) even for off-line zeros: the real part of \( (a-1/2)^2-(\rho-1/2)^2\) is strictly positive for \(0\le \Re\rho\le1\), and \(c_\rho\) is its reciprocal times a positive integer. On the line \(c_\rho\) is positive real and \(|w_\rho|=1\).

The positive moment germ has an exact zero-free-input formula:
\[
U(z)=\sum_{n\ge0} u_n z^n
=\sum_\rho\frac{c_\rho}{1-w_\rho z}
=\frac{g(s(z))-g(B)}{d}.
\]
Indeed \(s(z)-\rho=(A-\rho)(1-w_\rho z)/(1-z)\), so the individual term is \(m_\rho/[(1-z)(\rho-B)(s(z)-\rho)]\); partial fractions and \( (1-z)(s(z)-B)=d\) give the derivative difference via the Hadamard product. All differences and the moment sums at fixed order are absolutely convergent. Functional equation gives \(g(B)=-\overline{g(A)}\); the right side and its constant can therefore be computed at \(A>1\), not through evaluation at a zero or an unproved half-plane. In particular \(u_0>0\) for a nonempty zero multiset.

Set \(u_{-j}=\overline{u_j}\), keeping \(u_0\) real. The following are equivalent:
1. all nontrivial zeros are on the line;
2. every Hermitian Toeplitz matrix \((u_{i-j})_{0\le i,j\le N}\) is positive semidefinite;
3. \(|u_j|\le u_0\) for every \(j\ge1\).

For 1 implies 2, the quadratic form is a positive weighted sum of squared magnitudes on the circle. For 2 implies 3 use the principal blocks on \(0,j\). For 3 implies 1 the germ is analytic in the disk. An off-line zero, after reflection if needed, gives a pole inside it at \(1/w_\rho\), with nonzero multiplicity and no alias under the injective Cayley map. This is a normalization of the prior fixed-height signal that produces a positive Gram condition, not a claim that a generic tournament adjacency matrix is positive. Compare [Bombieri and Lagarias on positivity criteria](https://websites.umich.edu/lagarias/doc/bombieri.pdf).

## A single real stream even on polynomially spaced coefficient addresses

Let \(P\in\mathbb Z[t]\) be nonconstant with \(P(0)=0\) and positive leading coefficient, for example \(P(k)=8k\) or \(k^4\). Write \(n=P(k)\), ignoring the finitely many nonpositive indices. Then GRH is equivalent to
\[
\Re u_{P(k)}\le u_0\quad\text{for all tested }k,
\]
and even to the weaker upper bound \(O_\varepsilon(e^{\varepsilon P(k)})\), for every \(\varepsilon>0\), on this *one real* readout.

Proof of detection: if a zero is off-line, \(R=\max_\rho |w_\rho|>1\) exists, is attained by finitely many distinct modes, and has a strict gap to the others because \(w_\rho\to1\). Thus \(u_n=R^n\sum_{\rm outer}c_\rho e^{2\pi i n\theta_\rho}+O((R')^n)\), \(R'<R\). The real sum is strictly positive when all phases are sufficiently close to 1 since \(\Re c_\rho>0\). That simultaneous return occurs infinitely often at \(n=P(k)\). For completeness, express the finitely many angles in the basis \(1,\alpha_1,\ldots,\alpha_s\) over \(\mathbb Q\) and clear denominators by \(D\). For \(k=Dm\), \(P(k)/D\) is a nonconstant integer polynomial. By [Weyl's polynomial equidistribution theorem](https://doi.org/10.1007/BF01475864), \((P(Dm)/D)(\alpha_1,\ldots,\alpha_s)\) is equidistributed mod one: any nonzero integer combination has irrational leading coefficient. This gives a positive fraction of returns along multiples of \(D\) (all rational phases return when \(s=0\)). No choice of off-line ordinate or observation height is needed. No claim is made for prime indices or arbitrary thinning. For example a formal completion with just the two real mirror roots \(1/4,3/4\), at \(A=2\), gives \(u_n=(16/35)((-7/5)^n+(-5/7)^n)\), so a one-sided upper test on all **odd** coefficient indices misses the growth. All mirror products in the supplied PDF hold in that countermodel.

This is sampling **coefficient addresses** \(n=k^4\), not sampling a Chebyshev function at \(x=k^4\) and not restricting primes to fourth powers. Those are different operations.

## The independent problem is now a first-prime estimate

For Dirichlet \(L\)-functions the square and higher exponent terms can all be removed from that last criterion. For \(n\ge1\), define
\[
p_{\chi,n}=-\frac1d\sum_p \frac{\chi(p)\log p}{p^A}\,
                      L_n^{(-1)}(d\log p),
\]
where \(L_n^{(-1)}\) is the ordinary associated Laguerre polynomial defined by \(\sum_{n\ge0} L_n^{(-1)}(x)z^n=e^{-xz/(1-z)}\). In the primitive principal case (zeta), **add** \([z^n](1/(d(s(z)-1)))\) to this definition; it centers the pole of the first-prime contribution. Each fixed \(n\) prime sum is absolutely convergent at \(A>1\).

Then \(u_n=p_{\chi,n}+O_\chi(n+1)\). Indeed for \(|z|=1-1/n\), \(n\ge2\), the Cayley real part is \(\sigma\ge1/2+c/n\). The absolute prime-square contribution is \(O(\sum_p(\log p)p^{-2\sigma})=O(n)\) by Chebyshev and partial summation. Higher powers have a bounded absolute sum already at \(\sigma=1/2\); Cauchy's estimate now bounds their coefficients and those of squares on the stated circles. Conductor terms are constant. For each real gamma pole \(r=-\kappa-2j\), the corresponding log-derivative difference from \(A\), after division by \(d\), gives \(z/((A-r)^2(1-w_r z))\); these coefficients are uniformly bounded upon summing, since \(|w_r|<1\). The remaining pole-clearing term at zero is bounded in the disk. The argument likewise removes prime-ideal powers for a finite-order Hecke character, with the standard completion and the prime-ideal Chebyshev bound; the Dirichlet Lean result is not imported to those broader cases.

Therefore it suffices to establish \(\Re p_{\chi,P(k)}\ll_{\chi,\varepsilon} e^{\varepsilon P(k)}\) for every positive \(\varepsilon\). The signed first-prime stream is the remaining arithmetic obstruction. Rounding the real signal within one unit and using the [existing one-arc compiler](../path_cycle_arc_gain_spectra_20261202/README.md) makes it an actual sequence of tournament path-count gains, with a unique Hamiltonian cycle at both ends of each gadget; that property is not by itself any bound on the gain. Under the cited Dirichlet theorem these gain estimates follow. For an independent tournament proof the missing step is to derive the first-prime upper bound from incidence data without assuming zero confinement (or importing that theorem). Neither unconditional mirror pairing nor positivity of unrelated path counts establishes it.
