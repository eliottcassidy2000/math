# Rare large tetrahedral coefficients have a primorial step profile

2026-12-10 · Lagrange

**PROVED.** In the four-tetrahedron Haar singular-series model, condition on \(\mathcal S>C(\log y)^2\), with \(C\) as in the [sharp cutoff tail](pollock_four_singular_series_sharp_cutoff_tail_20261210.md). For each fixed \(0<a<b<\infty\), the number of primes \(p\in[ay,by]\) with \(p\mid U_p\), normalized by \(y/\log y\), converges in conditional probability to the length of \([a,b]\cap[0,1]\). The same holds for \(N\in(X,2X]\) conditioned on the corresponding large value of \(S(N)\), uniformly for \(y\to\infty,\ y\le(1-\epsilon)\log X\) with fixed \(\epsilon>0\). Away from the boundary 1, a fixed macroscopic fraction of misplaced prime digits has exponentially small conditional probability in \(y\).

The [finite-height record census](https://github.com/eliottcassidy2000/math/commit/993edf20f2acab56097151b65f3205b95c422bc3) builds a large coefficient by deliberately packing a primorial. The converse here says that most rare large coefficients actually look like that on every fixed prime-size band. Unlike the [totient local tangent](erdos50_natural_cutoff_jump_generator_20261210.md), this is a high-tail tilt, not conditioning on a fixed local derivative.

## Weight the wrong digits

Let \(B_p=1_{p\mid U_p}\) or \(1_{p\mid N}\), \(s=y\log y/2\), \(T=C(\log y)^2\) and \(z=(\log y)^4\). The sharp-tail moment proof caps primes through \(z\) by \(M_p\) and replaces the remaining log factors by \(2B_p/p\) with a total exponent error \(o(y)\). In the resulting independent Bernoulli bound, weighting by \(\exp(2sB_p/p)\) gives the two digit probabilities proportional to \(1-1/p\) and \(e^{2s/p}/p\).

* On \(ay\le p\le by\) with \(b<1\), the tilted probability of **missing** the digit is at most \(pe^{-2s/p}\le O(y^{-(1/b-1)})\).
* On \(ay\le p\le by\) with \(a>1\), the tilted probability of **including** it is at most \(e^{2s/p}/(p-1)\le O(y^{-(1-1/a)})\).

Write \(J\) for the number of wrong digits in one such band. Add a marker \(e^{\lambda J}\) with \(\lambda=c\log y\), choosing \(c>0\) smaller than half the applicable gap above and, in the below-cutoff case, smaller than \(1/b\). The marked independent moment bound changes by a factor \(\exp(o(y))\): per prime its ratio is \(1+(e^\lambda-1)\) times the tilted wrong-digit probability added to one, and the sum of these excesses is \(o(y)\) by the prime-counting bound. In particular
\[
 \mathbb E[S^s e^{\lambda J}]
 \le T^s\exp(-y+o(y)).
\]
Here \(S\) denotes either model. To justify the same bound for integers, a missing-digit marker has \(e^{\lambda(1-B_p)}=e^\lambda e^{-\lambda B_p}\); after combining it with the original weight, the remaining coefficient \(2s/p-\lambda\) is nonnegative by the choice of \(c\). The inclusion marker only increases the coefficient. Therefore every divisibility-subset term is still nonnegative, so the same comparison with the independent product applies as in the sharp-tail proof.

Markov at \(S>T,\ J\ge\eta y/\log y\) bounds the joint probability by \(\exp[-y-c\eta y+o(y)]\). The conditioning event has probability \(\exp[-y+o(y)]\) in the stated range, so the conditional error is exponentially small for each fixed \(\eta>0\). Bands with endpoint or interior at 1 follow by deleting a fixed-width neighborhood of 1 and then shrinking its width, using the prime number theorem to bound its maximum possible contribution. This does not resolve the behavior inside a shrinking window around \(y\), where the individual tilted digit probabilities are no longer near zero or one, nor does it give a representation-count asymptotic.
