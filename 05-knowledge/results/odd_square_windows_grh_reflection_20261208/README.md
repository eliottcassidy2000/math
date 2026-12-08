# Odd-square windows and a complete reflection address space for Dirichlet GRH

This joins the [odd-square {2,3,11} audit](https://github.com/eliottcassidy2000/math/commit/4e8f39478a1b5b3cddd3c3374d3512f05324569f), [sum-graph reflection walks](https://github.com/eliottcassidy2000/math/commit/e34a31e05585719a17565c1ab8acc35c44db7054), [Pythagorean braid relays](https://github.com/eliottcassidy2000/math/blob/b8f0adda1ddb1cb22a59de48b2da1b57f7edb865/05-knowledge/results/pythagorean_baxter_tournament_relays_20261208/README.md), and [the earlier exact GRH relay](https://github.com/eliottcassidy2000/math/blob/7dc20d5fbbe9a92299a716bdd320ca3f3aec85e6/05-knowledge/results/dirichlet_grh_tournament_character_relay_20261208/README.md).

**Status.** Exact reformulations and a correlation obstruction, not a new prime estimate or independent proof. The Alpöge–Claude/Sernau Dirichlet GRH proof has [independent machine verification](https://math.mit.edu/~drew/shortgrh/). The goal below is a different route to its needed estimate.

## What {2,3,11} actually measures

Take shells \(I_j=((2j-1)^2,(2j+1)^2]\). If both a prime \(p\) and its double are in \(I_j\), then \(2(2j-1)^2<(2j+1)^2\). This already fails at \(j=3\) and keeps failing, while \(j=1,2\) give exactly \(2,3\) and \(11\). This is a sharp scale cutoff: the shell length \(8j\) grows linearly and a doubling shift grows quadratically. The three primes are also among the factors of the known proof's base conductor \(18480=2^4\cdot3\cdot5\cdot7\cdot11\), hence their nonunit prime powers are deleted in its address \(n\equiv1\bmod18480N\). This is an exact compatibility but not a derivation of that conductor or the main inequality; being a small-shell exception gives no asymptotic cancellation.

## The square-sum moves really generate the entire address clock

On residues modulo any \(q\), let \(R_s(x)=s-x\). The three square-sum matchings from the \(3,4,5\) triple have targets 9,16,25. Their two successive reflection differences give
\[
R_{16}R_9:x\mapsto x+7,\qquad R_{25}R_{16}:x\mapsto x+9.
\]
Four copies of the first followed by three inverse copies of the second give \(+1\), since \(4\cdot7-3\cdot9=1\). Consequently **no residue class is unreachable** in the full modular reflection representation, for any modulus. This is not asserted for the truncated square-sum graph on a finite interval: that graph deletes reflections that leave the interval.

For an arithmetic readout let \(c_b(X)\) be the centered ramp-weighted prime mass in residue b, for b a unit, and zero for nonunits. More precisely sum \(\Lambda(n)(1-n/X)\) in that residue and subtract \(X/(2\varphi(q))\) there. Form the signed difference of two nonnegative readouts \(\mathcal C_X=\sum_b c_b(X)T^b\) after marking the shift \(T:x\mapsto x+1\) by the reflection word above. The matrices \(T^b\) have pairwise disjoint supports. Hence
\[
\|\mathcal C_X\|_{\rm HS}^2/q=\sum_b |c_b(X)|^2,\qquad
\sum_{\chi\bmod q}\left|\sum_b c_b(X)\chi(b)\right|^2
=\varphi(q)\sum_b |c_b(X)|^2.
\]
The second equality is multiplicative character orthogonality, not an assertion that a multiplicative character is an eigenvector of additive translation. For each fixed \(q\), the [previous spectral criterion](https://github.com/eliottcassidy2000/math/blob/7dc20d5fbbe9a92299a716bdd320ca3f3aec85e6/05-knowledge/results/dirichlet_grh_tournament_character_relay_20261208/README.md) now makes the same GRH bound an energy bound on a sum of square-reflection words. Any such finite marked transition can use the input/output tournament relays from that construction. The reflection group solves reachability; the input weights still determine cancellation.

## Odd-square samples are sufficient for the existing one-sided criterion

Use the [prime remainder of the verified proof route](https://www.pmf.unizg.hr/_news/82685/grh.pdf#page=10). For a qualifying pair \((d,q)\) put \(\lambda(n)=\Lambda(n)(1-(n/d))1_{n\equiv1\bmod q}\), \(S(t)=\sum_{n\le t}\lambda(n)\), and
\[
R(X)=W(X)-\frac{\log X}{\varphi(q)}-c_{d,q},\qquad
W(X)=\sum_{n\le X}\lambda(n)(1/n-1/X).
\]
At consecutive odd squares \(a,b\), the exact recurrence is
\[
W(b)-W(a)=S(a)(1/a-1/b)+\sum_{a<n\le b}\lambda(n)(1/n-1/b).
\]
It reads one prefix bucket and the new shell. Moreover \(R'(t)=(S(t)-t/\varphi(q))/t^2\) almost everywhere, with continuity at each prime power. The elementary \(S(t)\ll t\) follows from \(0\le\lambda(n)\le2\Lambda(n)\) and Chebyshev's bound (even \(S(t)\ll t\log t\) would suffice after absorbing a logarithm in epsilon). Since \(b-a\ll\sqrt a\), every point between the samples differs from the left sample by \(O(a^{-1/2})\). Therefore proving the one-sided square-root estimate **only at odd squares**, for all sufficiently large endpoints and the same arithmetic family of \((d,q)\), suffices for the continuous estimate used in the analytic deduction. This does not prove the endpoint estimate itself.

A second exact criterion uses raw character sums: put \(e_j=\sum_{n\in I_j}\Lambda(n)\chi(n)-\delta_\chi|I_j|\). Then \(\sum_{j\le J}e_j\ll_{q,\epsilon}J^{1+\epsilon}\) for every fixed q and character is equivalent to GRH. Forward is the standard explicit-formula bound at \((2J+1)^2\); reverse fills the gaps by \(O(\sqrt X\log X)\) using the interval width, then uses the Chebyshev-sum criterion.

## Where to press, and what fails

Diagonal shell energy at natural scale cannot prove that prefix bound. For example, \(\sum_{j\le J}|e_j|^2\ll J^2\) only yields \(O(J^{3/2})\) by Cauchy–Schwarz, and the model \(e_j=\sqrt j\) attains that exponent. It is even compatible with nonnegative synthetic counts added to a linearly growing shell baseline. One must keep and bound the off-diagonal correlations, or reproduce the known one-sided bound by another arithmetic argument. In particular no permutation of the residues, no gap gcd, and no reflection pairing on its own will rule out that coherent bias. The new geometry makes the target finite and named: adjoining a shell must control its signed correlation with the accumulated prefix, not just its own energy.

Run `node replay.js` for the exact reflection word, {2,3,11} finite control, and a numerical check of the endpoint recurrence. The analytic identities and bounds above are proved symbolically, not inferred from that sample.
