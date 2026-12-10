# The shrinking semiprime seam: two Poisson mechanisms on one scale

The fixed-\(X/y^2\) [contact theorem](harmonic_unread_prime_hypergraph_buchstab_and_semiprime_seam_20261210.md) and [least-prime exit theorem](harmonic_joint_contact_poisson_square_root_transition_20261210.md) describe a semiprime-dominated report at the first contact scale. At a shrinking shell there is a second crossover, where repeated prime draws and contacts between genuinely different semiprimes both survive.

Fix \(a\ge0\), take \(y\to\infty\), and choose \(X=y^2(1+\delta)\) with \(\delta/(y^{-1/3}(\log y)^{2/3})\to a\). For the nontrivial shell take \(\delta\ge0\); the statement at \(a=0\) includes \(\delta=0\). Draw \(k\) independent uniform \(y\)-rough positive integers up to \(X\), from a population of size \(N=\Phi(X,y)\), and suppose \(k/\sqrt N\to\lambda>0\). Then:

* Pairs of repeated prime draws converge to Poisson with mean \(\lambda^2/2\).
* Pairs of genuinely different draws sharing an unread prime, marked by \(t=(q-y)/(\delta y)\), converge to an independent Poisson point process with intensity \(\lambda^2 a^3(1-t)^2\,dt\) on \([0,1]\), with total mean \(\lambda^2a^3/3\).
* Within the latter process, the pairs whose first unread prime agrees have intensity \(\lambda^2a^3(1-2t)_+^2\,dt\), so their total mean is \(\lambda^2a^3/6\). The two complementary classes are independent Poisson processes, also independent of the repeat-prime count.

The event at \(a=0\) in the last two statements is empty in the limit and needs no mark when \(\delta=0\).

## Counting the two sources

The pool is 1, primes, and semiprimes; \(N\sim y^2/(2\log y)\). All semiprime factors are in \((y,(1+\delta)y]\), an interval of span \(W=\delta y\). If \(a>0\), \(W\) is of order \(y^{2/3}(\log y)^{2/3}\). Use [Guth--Maynard, Corollary 1.3](https://arxiv.org/abs/2405.20552) for all prime intervals on this scale. In particular, uniformly for subintervals of this shell, prime count is length divided by \(\log y\) plus \(o(W/\log y)\): for very short subintervals a trivial bound below \(y^{0.60}\) suffices, while all longer ones satisfy the stated theorem. For \(a=0\), dominate the possible semiprime and mixed events by the larger shell with any fixed positive \(a_0\), then send \(a_0\downarrow0\).

At \(q=y+tW\) prime in the shell, it divides
\[
 n_q=\pi(X/q)-\pi(y)
       =(W/\log y)(1-t+o(1))
\]
semiprimes, uniformly. Requiring that the other prime factor be at least \(q\) instead gives \(n'_q=(W/\log y)((1-2t)_++o(1))\); including an exact square changes the count by at most one. These are first-order Taylor expansions in \(\delta\). Conditional on drawing one sample, the probabilities of these memberships are respectively \(n_q/N\) and \(n'_q/N\). A pair of genuinely different semiprimes has at most one shared prime. The mean contact count on a mark set is therefore the sum of \(n_q(n_q-1)\binom{k}{2}/N^2\) over the relevant \(q\). The prime number theorem on the shell replaces the sum by \((W/\log y)\) times the corresponding integral, giving \(\lambda^2 a^3(1-t)^2\,dt\), since \(W^3/(y^2(\log y)^2)\to a^3\). Replacing \(n_q\) by \(n'_q\) gives the exit intensity.

Pairs with identical semiprime value have expectation \(O(\#\{\text{semiprimes in pool}\}/N)=o(1)\). Mixed prime/semiprime contacts have expectation \(O(\sum_q n_q/N)=o(1)\). Both bounds use \(\sum_q n_q=O((W/\log y)^2)=o(N)\). Repeated prime draws have expectation \(\binom{k}{2}\#\{\text{primes in pool}\}/N^2\to\lambda^2/2\). Excluding 1 is harmless.

## Independence of the limiting mechanisms

Use the [Arratia--Goldstein--Gordon dependency-neighborhood Poisson theorem](https://dornsife.usc.edu/larry-goldstein/wp-content/uploads/sites/221/2023/06/AGG-1.pdf) on the indicators indexed by sample pair and by finitely many disjoint mark and event classes. Different sample pairs with no common label are independent, and event classes on the same pair are mutually exclusive. For one shared sample label, the probability of another event conditional on that sample value is always at most
\[
 \frac{1}{N}+\frac{2\max n_q}{N}=O(N^{-1}+\delta/y)=o(1/k).
\]
This uses that each eligible semiprime has only two factors. Each event has unconditional probability \(O(k^{-2})\) by the mean calculation, so the sum of joint probabilities over intersecting pairs is \(O(k^3)\cdot O(k^{-2})\cdot o(k^{-1})=o(1)\). The product-of-probabilities error is \(O(k^3k^{-4})=o(1)\). The approximation yields independent Poisson limits in disjoint mark intervals and classes; the compact interval and convergence of the intensity measures give the stated marked limits.

The scale \(W\asymp y^{2/3}(\log y)^{2/3}\) is the point where a report contains both arithmetic cofactor-sharing and ordinary repeated samples. At that scale checking just the number of unread contacts does not determine how many actual simultaneous exits occurred.
