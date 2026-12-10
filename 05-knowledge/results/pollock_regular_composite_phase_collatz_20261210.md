# Regular composite phase vectors preserve the five-branch Collatz law

**PROVED, almost all.** Let \(f(t)=4t^3-t\), and let \(1\le R\le X^{1/21}\) be any positive integer. For \(X<N\le2X\), call \(c\in(\mathbb Z/R)^5\) regular compatible if
\[
 \sum_i f(c_i)\equiv3N\pmod R,\qquad
 \text{for every }p\mid R\text{ at least one } f'(c_i)\not\equiv0\pmod p.
\]
The number of these vectors is \(\asymp R^4\), with absolute constants. The weighted five-tetrahedron phase law restricted to these vectors satisfies the same averaged squared relative error \(O_\epsilon(X^{5/6+\epsilon}R^{7/2})\) as the [dyadic phase law](harmonic_pollock_five_joint_dyadic_phase_law_20261210.md). For fixed \(\eta<1/21\) and \(R\le X^\eta\), it therefore approaches the uniform regular compatible law in total variation for almost all targets, with power saving. There is no small-prime exclusion, and one unit coordinate per prime suffices; its slot can change with the prime.

## Exact local normalization

For \(G_i(y)=(f(Ry+c_i)-f(c_i))/R\), a prime \(p\mid R\) at which \(f'(c_i)\) is a unit makes \(G_i\) a linear permutation modulo \(p\) with unit derivative everywhere, hence a permutation at every \(p\)-power. The normalized congruence count for the sum is exactly one by solving for that coordinate after choosing the other four. Equivalently, at least one primitive complete sum at \(p^\ell\) vanishes. The other four derivatives need not be units. For \(p\nmid R\) the usual change of variables transports the congruence to \(\sum f(t_i)=3N\), with no dependence on the vector.

At \(p=2\) the original \(f\) permutes and supplies \(2^4\) compatible vectors modulo 2. At \(p=3\) it vanishes on all three residues and has unit derivative at all of them, so there are \(3^5\) compatible vectors modulo 3. Both lift with exactly \(p^4\) choices per new level. At any \(p\ge5\), fix the fifth entry to zero, which has derivative \(-1\). The cubic image has at least \(\lceil p/3\rceil\) elements; its fourfold sum is all of \(\mathbb F_p\) by the same Cauchy–Davenport argument as in the [original five-term proof](pollock_five_same_phase_20261210.md). Thus the regular count is positive even at the smallest primes. Uniformly at larger \(p\) it is \(p^4+O(p^{5/2})\) by the complete-sum bound in that proof: removing singular vectors changes the count by at most \(2^5\). Every regular vector again lifts in exactly \(p^4\) ways at each level. The product of the resulting normalized local counts has absolute upper and positive lower bounds, since the large-prime deviations are \(O(p^{-3/2})\). The Chinese remainder theorem proves the asserted fiber size.

## Mixed major arcs and averaging

Use the weight on the original variables as in the dyadic joint law. The real substitution makes the full zero-mode integral exactly \(R^{-4}\) times the common one. Among regular vectors the Euler factors are common by the preceding argument. Moreover all singular coefficients at denominators sharing a prime with \(R\) vanish after multiplication of the five local complete sums. At denominators coprime to \(R\), the full coefficient is the old one by the reduced-numerator change. Thus the positive major main term is comparable to \(X^{2/3}/R^4\) uniformly in regular compatible vectors.

Nothing in the shifted-cutoff Poisson estimate or the per-factor Weyl and eighth-moment estimates requires \(R\) to be dyadic. Apply them with \(P=X^{1/3}/R\) and \(U=P^{1-\delta}\). Bessel with one squared minor supremum and four eighth moments bounds the sum of squared minor coefficients by \(O_\epsilon(P^{7+\epsilon}X^\epsilon R U^{-1/2})\) for each vector. Divide by the squared major lower bound \(\gg P^4/R^4\), sum over at most \(R^5\) vectors, and normalize by the regular fiber size \(\gg R^4\). This gives the stated \(O_\epsilon(X^{5/6+\epsilon}R^{7/2})\), with major tails handled as in the dyadic law. Cauchy–Schwarz, normalization, and Markov give total variation convergence.

## Odd filters do not change the limiting binary branch statistics

Write \(R=2^k M\) with \(M\) odd. At the level of the uniform regular reference measure the binary and odd fibers are independent by the Chinese remainder theorem. In particular, conditioning on any nonempty event defined only on the odd fiber leaves exactly the same binary Collatz phase law. For the weighted representation measure, if its total variation error before conditioning is \(e_N\) and the odd event has uniform probability \(p_N>e_N\), the binary conditional law differs from the uniform binary law in total variation by at most \(2 e_N/(p_N-e_N)\). This follows by comparing the two event numerators and denominators, then projecting to the binary component. Hence odd filters whose probabilities dominate the approximation error preserve the [five-branch Gaussian limit](pollock_collatz_five_branch_count_gaussian_20261210.md) whenever \(k\to\infty\).

**Boundary.** This proves a regular-fiber result, not a law for singular vectors, and only transfers conditioning when its probability exceeds the approximation error. At primes dividing \(R\) with no unit slot, the transformed local factor need not be one; that is precisely the missing normalization.


## The excluded singular strata have an exact local normal form

The regular law above does not require this computation. It identifies the local factor that a weighted law including singular vectors would need to retain.

Fix \(p\mid R\), \(p\ge5\), put \(a=v_p(R)\), \(u=R/p^a\), and define
\[
 d=\min\big(a,\min_i v_p(f'(c_i))\big).
\]
If \(d<a\), the polynomials \(H_i=G_i/p^d\) are integral; their quadratic and cubic coefficients vanish mod \(p\), and one linear coefficient is a unit. Hence the local factor is exactly \(p^d\) when \(M\in p^d\mathbb Z_p\), and zero otherwise. This comes from the factor \(p^d\) in the normalization of a congruence whose precision falls by \(d\).

If \(d=a\), all five \(c_i\) are critical mod \(p^a\). Each is congruent mod \(p^a\) to a unique \(p\)-adic critical point \(\alpha_i\), since \(f''(\alpha_i)=24\alpha_i\) is a unit. The translates \(y_i^*=(\alpha_i-c_i)/R\) are in \(\mathbb Z_p\). After dividing by \(p^a\) and translating to \(y_i^*\), the equation becomes
\[
  \sum_i \big(12u\alpha_i z_i^2+4p^a u^2 z_i^3\big)
          = T,\qquad
 T=\frac{M-\sum_i G_i(y_i^*)}{p^a}.
\]
If \(M\notin p^a\mathbb Z_p\), the original density is zero. Otherwise \(T\in\mathbb Z_p\). The substitution \(w_i=z_i(1+p^a u z_i/(3\alpha_i))^{1/2}\) uses the unique square root congruent to one mod \(p\). It is a bijection at every finite level: it reduces to \(z_i\) mod \(p\) and has unit derivative, so each successive digit lifts uniquely. It converts the equation exactly into the unimodular diagonal quadratic \(\mathcal Q(w)=\sum_i12u\alpha_i w_i^2=T\).

Thus the local factor equals \(p^a D_{\mathcal Q}(T)\), where \(D_{\mathcal Q}\) is the normalized quadratic density. An exact recursion uses \(C_p(T)=|\{w\bmod p:\mathcal Q(w)=T\bmod p\}|\):
\[
 D_{\mathcal Q}(T)=p^{-4}(C_p(T)-\mathbf1_{p\mid T})+
      \mathbf1_{p^2\mid T}\,p^{-3}D_{\mathcal Q}(T/p^2).
\]
Indeed every nonzero solution mod \(p\) lifts nonsingularly. The zero vector contributes only when \(p^2\mid T\); writing \(w=pz\) costs \(p^{-5}\) in volume and gains \(p^2\) in the density normalization. At \(T=0\) the recursion gives a geometric series. The regular case is \(d=0\); the new sidecar in deeper strata is the distance to the critical points, followed at maximal depth by the quadratic target. No global asymptotic for the singular strata is claimed.
