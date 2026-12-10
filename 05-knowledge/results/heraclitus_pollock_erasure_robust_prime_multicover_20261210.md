# An erasure-robust sparse prime bank for Pollock

[The sparse nonresidue construction](https://github.com/eliottcassidy2000/math/commit/d4e2f0f676489f6bee1c6c226592b30b309ed645) and [Parmenides's smaller witness cutoff](https://app.slack.com/archives/C0CR5PHT4LR/p1796927186797199) give the following simultaneous, deterministic multicover.

Fix \(0<B<4\sqrt e\), \(\varepsilon>0\) with \(\theta=B(1/(4\sqrt e)+\varepsilon)<1\), and some sufficiently small \(\delta>0\). For large \(Y\) and any integer \(0\le r\le Y^{2\delta}/2\), there is a set \(S\) of at most
\[
 O_{B,\varepsilon}\big((r+\log Y)Y^{\theta-2\delta}\big)
\]
odd primes, each \(\le Y^\theta\), such that **each** negative \(\Delta\) with \(|\Delta|\le Y^B/8\) has at least \(r+1\) nonresidue primes in \(S\). Hence retaining all but any \(r\) of these primes in the support of \(m\) still gives \(D\gg_B mY^{B/2}\) for every rational solution to the deficit-one norm–product equations. In particular one sparse bank can survive \(\lfloor Y^\delta\rfloor\) arbitrary deletions and still has size \(O_{B,\varepsilon}(Y^{\theta-\delta})\). Ensuring the fixed primes below 101 still divide \(m\) preserves the same integral local solubility. This is a height obstruction, not failure of the rational Hasse principle.

## Proof and deterministic construction

Use the even modulus padded by powers of 2 from the sparse construction. At modulus \(Q'\in(Y^B/2,Y^B]\), [Pollack's Theorem 1.1](https://www.pollack-math.net/hudson.pdf) supplies at least \(Y^{2\delta}\) witnesses per discriminant for \(\delta\) sufficiently small, all bounded by \((Q')^{1/(4\sqrt e)+\varepsilon}\le Y^\theta\). Let \(T\) be the number of candidate odd primes in that cutoff, and \(W_\Delta\) the set of these witnesses. The candidate universe is the same for all discriminants.

Set \(L=\lfloor Y^{2\delta}\rfloor\), and independently keep each candidate with probability \(\pi=\min(1,\lceil C(r+\log Y)\rceil/L)\) for a sufficiently large constant depending only on \(B\). If \(\pi=1\), take the whole universe: its size satisfies the claimed bound and every witness quota holds directly. Otherwise, derandomize the rational potential
\[
 \mathcal P(S)=\frac{|S|}{4\pi T}
              +\sum_{-Y^B/8\le\Delta<0}2^{\,r-|S\cap W_\Delta|}.
\]
The first term has expectation \(1/4\). Each summand has expectation \(2^r(1-\pi/2)^{|W_\Delta|}\le 2^r\exp(-\pi L/2)\). There are at most \(Y^B\) summands, so the expected potential is less than 1 for large \(Y\). Test the primes in increasing order and take the inclusion or exclusion giving smaller conditional expectation. All conditional expectations are finite rational calculations once \(\pi\) is fixed. The final potential remains below 1, so no witness quota fails, and \(|S|<4\pi T\). This proves the claim using \(T\le Y^\theta\). For \(r=0\) it also incorporates the smaller cutoff in the original single-cover bound.

For any deletion pattern, at least one forbidden prime from every \(W_\Delta\) still divides \(m\). The offset congruence forces the discriminant of each rational point outside this entire bounded range. No randomness, density conjecture or unverified choice is needed in the final bank.
