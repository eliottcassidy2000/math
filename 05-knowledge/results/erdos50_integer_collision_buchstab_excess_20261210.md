# Rough cofactors force totient-collision excess at arbitrarily small polynomial exponents

**PROVED lower bound and an exact restricted-channel asymptotic.** The [finite-integer three-scale result](erdos50_integer_totient_collision_three_scales_20261210.md) uses one large prime to show the independent model undercounts for fixed exponents \(a>e^{-\gamma}\). Allowing a rough cofactor, instead of just one prime, gives a Buchstab factor. It detects strict undercount already at \(a=1/3\), and at infinitely many fixed exponents accumulating at zero. It does not identify the total collision law at polynomial scales.

Fix \(0<a<1\) and \(h=X^{-a}\), and a finite family of nonzero rational vector marks \(v_p\). Let \(\mu_X\) be the uniform law of
\[
 W(n)=\sum_{p\mid n}-\log(1-1/p)\,v_p,\qquad 1\le n\le X .
\]
Write \(J_q=\prod_p(1+(p-1)^{-q})\) for real \(q>1\). Then
\[
 \liminf_{X\to\infty} (a\log X)^q
       \int \mu_X(B(x,h))^{q-1}\,d\mu_X(x)
    \ \ge\ \omega(1/a)^q J_q ,
 \tag{1}
\]
where \(\omega\) is Buchstab's function. For integer \(q=k\ge2\) the same lower bound applies to the probability that **all pairwise distances** between the \(k\) copies are at most \(h\). It therefore also applies to the scalar readings \(\varphi(n)/n\), since on nonnegative log values the exponential map \(e^{-t}\) is \(1\)-Lipschitz.

## Exact coefficient of a fixed prefix channel

Fix a small prime cutoff \(Q\), and choose \(y=X^a(\log X)^2\). Retain just the integers \(n=gm\le X\) where every prime of \(g\) is at most \(Q\) and every prime factor of \(m\) exceeds \(y\) (including \(m=1\)). This is a unique decomposition, and \(n\) retains no primes in \((Q,y]\).

For each fixed \(g\), the [Buchstab–de Bruijn rough-number asymptotic](https://people.clas.ufl.edu/alladik/files/de-bruijn-on-the-number-of-uncancelled-elements-in-the-sieve-of-eratosthenes-1950.pdf) counts the available \(m\) as
\[
 \Phi(X/g,y)\sim \frac{X}{g\,a\log X}\,\omega(1/a),
\]
since \(\log(X/g)/\log y\to1/a\). Summing can be justified uniformly over all \(Q\)-smooth \(g\) with any fixed support \(S\subseteq\{p:p\le Q\}\): when \(X/g\ge y\) the standard rough-number upper bound is \(O(X/(g\log y))\), and \(\sum_{g:\operatorname{supp}(g)=S}1/g=\prod_{p\in S}(p-1)^{-1}\). When \(X/g<y\), only \(m=1\) occurs and there are \(O_Q((1+\log X)^{\pi(Q)})\) candidate \(g\)'s, negligible at this scale. Hence the normalized mass of the retained support-\(S\) component is asymptotic to
\[
 \frac{\omega(1/a)}{a\log X}\prod_{p\in S}(p-1)^{-1}.
\]

Each rough \(m\le X\) has at most \(O_a(1)\) distinct factors, all exceeding \(y\), so its marked tail has norm \(O_a(1/y)=o(h)\). At fixed \(Q\), distinct rational-mark support values are separated by a positive constant, by the largest differing prime valuation. Thus for large \(X\), every retained component has diameter less than \(h\), and no ball of radius \(h\) centered in a retained component meets another one. For the retained subprobability measure the real collision moment is exactly the sum of the \(q\)-th powers of these masses, and for integer \(q\) the pairwise version is identical. Consequently its scaled limit is
\[
 \omega(1/a)^q\prod_{p\le Q}\left(1+(p-1)^{-q}\right).
\]
The full probability and real moment dominate the restricted ones, since \(q-1>0\). Let \(Q\to\infty\) to obtain (1). If one uses real marks with colliding finite addresses instead, the same fixed-\(Q\) calculation groups the support masses before taking their \(q\)-th powers; the rational assumption here only avoids that grouping.

## Where the model must fail

For \(1/2<a<1\), one has \(1<1/a<2\) and \(\omega(1/a)=a\), agreeing with the old one-large-prime rail. At \(a=1/3\), the delay equation \((u\omega(u))'=\omega(u-1)\) gives
\[
 \omega(3)=\frac{1+\log 2}{3}=0.5643823935\ldots
      >e^{-\gamma}=0.5614594836\ldots .
\]
Thus the independent coefficient \(e^{-q\gamma}J_q\) is strictly too small at \(a=1/3\), and in a neighborhood by continuity. More generally the [Buchstab oscillation used by Maier](https://doi.org/10.1307/mmj/1029003189) gives \(\omega(u)>e^{-\gamma}\) at arbitrarily large fixed \(u\). The strict excess thus holds on infinitely many open intervals of fixed exponents \(a\) accumulating at \(0\). This does not claim a uniform relative excess along an arbitrary sequence \(a=a(X)\to0\); the differences from the limiting Buchstab constant themselves tend to zero.

**Next test:** upper bound the collision mass contributed by different prefixes at these polynomial scales. The sharp coefficient of the rough channel alone does not decide whether it exhausts the full law, even at \(a=1/3\).
