# Moderate-jump tail transfer at a hypothetical totient derivative

**PROVED, necessary condition for a positive derivative; [Erdős #50](https://www.erdosproblems.com/50) remains OPEN.** The [bounded-energy tail likelihood](erdos50_full_prime_tail_likelihood_erdos_20261211.md) can be extended to a growing energy window and to actual rare-event laws. The size of the window depends on the modulus of differentiability, not on a presumed power-rate error.

Use independent \(B_p\) of mean \(1/p\), set \(a_p=-\log(1-1/p)\), and write \(Z=\sum_p a_pB_p\). Suppose its distribution function \(F\) is differentiable at \(t\) with \(0<\lambda=F'(t)<\infty\). Let \(h=1/M,\ L=\log M\), and denote by \(\omega_M\) the derivative error modulus
\[
 \sup_{0<|v|\le 2/\sqrt M}
   \left|\frac{F(t+v)-F(t)}{v}-\lambda\right|.
\]
Fix a bounded interval \(I\) of positive length and condition on \(E=\{M(Z-t)\in I\}\). For a cutoff \(Y\), write \(Z=H_Y+T_Y\), \(W=MT_Y\). The exact likelihood of this conditioning on a tail configuration of weight \(w\) is
\[
 g(w)=\frac{\Pr(M(H_Y-t)\in I-w)}{\Pr(E)}.
\]

## A quantitative flat range

Assume \(1\le A\le L^{1/4}\), \(A\omega_M\to0\), and \(Y\ge M/(LA)\). For any \(1\le R\le M^{1/4}\), uniformly in \(0\le w\le R\),
\[
 \left|g(w)-1\right|
 \ \ll_{t,I}\ 
 (1+R+A)\omega_M+\frac{1+\log L}{L}
                  +\frac{L^{3/2}}{\sqrt M}.                    \tag{1}
\]
Hence one may choose \(R\to\infty\) with \(R\omega_M\to0\). This quantitative version uses the same adaptive cutoff as [the prefix tangent transfer](https://github.com/eliottcassidy2000/math/commit/060a6f2e702d903ff2c7a0ae19f8e5d614c60193), but controls a growing family of translated likelihoods.

**Proof.** The derivative gives \(\Pr(E)=h(\lambda|I|+O_I(\omega_M))\). An interval of length \(O_I(h)\) shifted backwards by \(w'h\), \(0\le w'\le\sqrt M\), has full-law mass \(O_{t,I}(h[1+\omega_M(1+w')])\), by subtracting the expansions at its two endpoints. This estimate transfers to the prefix after enlarging the interval to the right by \(h\) and dividing by \(\Pr(W\le1)\), since \(T_Y\ge0\) is independent. For all shifts use the rough bound \(O_{t,I}(h(1+w'))\), by enclosing in a centered interval and using total mass one outside a fixed derivative neighborhood.

Set \(\eta=1/L\). The independent tail obeys
\[
 \Pr(W>\eta)\ll(1+\log L)/L,\qquad
 \mathbb E W\ll A,\qquad \mathbb E W^2\ll L^{3/2}.              \tag{2}
\]
For the probability, first exclude any selected prime in \((Y,M]\); their total mean is \(O((1+\log L)/L)\) by dyadic prime counting. For \(p>M\) split the jumps larger than \(\eta/2\) (also \(O((1+\log L)/L)\) selection probability) from the smaller jumps, whose total expected scaled mass is \(O(\eta/L)\). The moment estimates follow from \(a_p\ll1/p\), the dyadic prime bounds, and independence: the first moment is \(O(M/(Y\log Y))\), and the variance \(O(M^2/(Y^2\log Y))\).

For an upper bound on the shifted prefix interval, enlarge it rightward by \(\eta h\) in the full law, and divide by \(\Pr(W\le\eta)\). The full-law expansion of that interval is uniform for \(w\le R\) with error \(O_I(h\omega_M(1+R))\). For the matching lower bound, shrink the full-law interval by \(\eta h\) on its left: if it lands there with \(W\le\eta\), the prefix lies in the desired interval. The loss from \(W>\eta\) is bounded by averaging the shifted prefix interval at \(w+W\). For \(\eta<W\le\sqrt M/2\), the refined interval bound costs
\[
 O_{t,I}\!\left(h\big[(1+\omega_M(1+R))\Pr(W>\eta)+\omega_M\mathbb EW\big]\right).
\]
For \(W>\sqrt M/2\), the rough interval bound costs \(O_{t,I}(h\,\mathbb EW^2/\sqrt M)\), using \(R\le M^{1/4}\). Divide by the normalizer and insert (2). This proves (1).

## Conditioning on a large tail event

Now take **\(Y=M\)** and any \(R\to\infty\) satisfying \(R\le M^{1/4}\) and \(R\omega_M\to0\). Uniformly for \(1\le u\le R/8\),
\[
 \frac{\Pr(W\ge u\mid E)}{\Pr(W\ge u)}=1+o(1),\qquad
 d_{\rm TV}\big(\mathcal L((B_p)_{p>M}\mid E,W\ge u),
                 \mathcal L((B_p)_{p>M}\mid W\ge u)\big)=o(1).       \tag{3}
\]
Thus a growing, exponentially rare tail event can be imposed without changing its leading probability or its conditional tail configuration law.

To justify relative, not just absolute, error, let \(N\) count the primes in \((M,2M]\). The [prime number theorem](https://circolomatematico.unipa.it/download/Charles-Jean_de_La_Valle_e_Poussin-Collected_Works-Oeuvres_Scientifiques_Vol.1.pdf) gives \(N\gg M/L\). Every jump there is at least \(1/2\). Selecting exactly \(k=\lceil2u\rceil\) such primes has probability at least \(c\binom Nk(2M)^{-k}\) for an absolute \(c>0\), by bounding the probability of all unselected coordinates below by the probability of all zeroes in that finite band. Since \(k\le3u\ll N\), this gives, uniformly in the indicated range,
\[
       \Pr(W\ge u)\ge \exp\big(-(3+o(1))u\log(Lu)\big).
\]
In the other direction, each jump above cutoff \(M\) is at most \(1+O(1/M)\). Put \(v=\tfrac12\log(Lu)\). Independence and \(e^{v x}-1\le v x e^{v x}\), together with \(\mathbb EW\ll 1/L\), give
\[
 \log\mathbb E e^{vW}\ll ve^{v(1+O(1/M))}/L=o(u\log(Lu)).
\]
Since \(1+W\le C e^W\), the expectation of \((1+W)1_{W\ge8u}\) is at most
\(C e^{-8u(v-1)}\mathbb E e^{vW}\), hence at most
\(\exp(-(4+o(1))u\log(Lu))\). This is negligible relative to \(\Pr(W\ge u)\), uniformly even for bounded \(u\ge1\). On \(u\le W\le 8u\) use (1), and outside it use the global \(g(w)\ll_{t,I}1+w\). Thus \(g\to1\) in \(L^1\) under the whole-tail law conditioned on \(W\ge u\). Its conditional expectation gives the ratio in (3); normalization gives the total variation assertion.

## Exponential tilting commutes with the landing condition in this range

Again take \(Y=M\). Let \(Q_\theta\) be the original product tail tilted by \(e^{\theta W}\) and normalized, for any real \(\theta\) with \(\mathbb E_{Q_\theta}W\le R/8\). Then (1) gives \(g\to1\) in \(L^1(Q_\theta)\), uniformly over these tilts. Indeed the tilted coordinates remain independent Bernoullis; for all large \(M\) each jump lies in \([0,2]\), so
\[
 \log\mathbb E_{Q_\theta}e^W
 \le \frac{e^2-1}{2}\mathbb E_{Q_\theta}W
 \le \frac{e^2-1}{16}R .
\]
The expectation of \((1+W)1_{W>R}\) is therefore \(O(e^{-cR})\), using \(1+W\ll e^{W/2}\). On \(W\le R\) use (1). In particular the tail moment generating function under \(E\) divided by the original one is \(1+o(1)\); and tilting the landed tail instead gives a law at total variation distance \(o(1)\) from \(Q_\theta\).

These conclusions apply at an unknown derivative-adapted range, not at an arbitrary polynomial jump scale. They do not exclude a positive derivative: the arithmetic obstruction must still come from how the finite prefix carries mass over those moving microscopic intervals.
