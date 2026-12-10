# Erdős #25: fractional tail covers at unbounded arity

**PROVED, conditional.** Sparse compatible-gcd certificates give a two-sided comparison between the Haar mass of a packet union and the best **fractional** cost of covering it by coarser marked faces. The arity of a packet can grow without bound. Under a uniform certificate, a.s. finitely many realized packets is equivalent to vanishing fractional cover cost of the tails, and the latter condition transfers to the activated integer problem. In particular the fractional cover need not be rounded to an integral one.

This combines the [marked bounded-size tail-cover analysis](https://github.com/eliottcassidy2000/math/commit/4303fff1cdc773f9271873535ee6769334613173), the [hub/edge budget](https://github.com/eliottcassidy2000/math/commit/6f6cb983082a6e969396263307305df0e0243e4e), and the [sparse gcd certificate](erdos25_conditioned_sparse_gcd_faces_erdos_20261210.md). Bounded rank is not asserted to be necessary for density; this is a replacement hypothesis on overlap.

## 1. Fractional covering LP and its Haar comparison

Packets \(C_i=[a_i]_{m_i}\) are labeled congruence classes, \(m_i>1\). Every packet has a finite list \(\mathcal F_i\) of nontrivial containing divisor faces \(F=[b]_d\), \(d>1\); label copies separately if needed. Suppose they have weights \(w_F\ge0\) such that every compatible pair, including the diagonal, satisfies
\[
 \sum_{F\in\mathcal F_i\cap\mathcal F_j}w_F\ge \gcd(m_i,m_j)-1,
 \qquad \sup_i\sum_{F\in\mathcal F_i}w_F/d_F\le K.
\]
In particular if each packet sees at most \(K\) different **compatible gcd values greater than one**, give it those faces and use \(w_F=d_F\). This bounds no number of prime factors of \(m_i\).

For a finite subsystem, minimize \(C=\sum_F x_F/d_F\) over \(x_F\ge0\) with \(\sum_{F\in\mathcal F_i}x_F\ge1\) for every \(i\). If \(\beta=\mu(\bigcup_i C_i)\), integration of the pointwise cover gives \(\beta\le C\). The LP dual packs \(y_i\ge0\) with \(Y_F=\sum_{i:F\in\mathcal F_i}y_i\le1/d_F\), maximizing \(Y=\sum_i y_i=C\). Define \(Z=\sum_i m_i y_i1_{C_i}\). Its mean is \(Y\). Compatible pairs contribute \((\gcd(m_i,m_j)-1)y_i y_j\) to its variance, and incompatible pairs contribute \(-y_i y_j\). Therefore
\[
 \operatorname{Var}Z\le\sum_F w_F Y_F^2
 \le \sum_F (w_F/d_F)Y_F\le KY .
\]
The support of \(Z\) lies in the packet union. Cauchy–Schwarz now gives
\[
 \frac{C}{C+K}\le\beta\le\min(1,C)
\]
for nonzero \(C\), with the empty case immediate. The subtraction of 1 matters: independent compatible pairs with gcd 1 incur no capacity at the empty face.

For a countable subsystem with \(\beta<1\), finite restrictions have cost at most \(K\beta/(1-\beta)\). Choose finite optimizers, truncate each \(x_F\) to 1 if necessary, take a coordinatewise convergent subsequence, and use the finite incidence lists to pass each constraint to the limit. Fatou bounds the limit's cost. For the successive tails \(i>N\), the Haar union masses \(\beta_N\) tend to the probability of infinitely many realized packets. Thus this probability is zero if and only if the tails admit fractional covers of arbitrarily small cost under the uniform certificate.

## 2. Why no integral rounding is needed for #25

If a packet is tested only for \(n\ge m_i\), each face used to cover it is tested at an already mature integer \(n\ge d_F\). For any assigned cover, **the sum of the active face weights at a hit is at least 1**. Consequently the activated union's normalized harmonic weight is at most \(C\) (or at most an absolute constant times \(C\) under equivalent cutoffs), using the standard one-class bound with activation. The same applies when an actual rule activates at modulus \(m\) and implies a packet of modulus \(m_i\mid m\).

For the [rational-anchor theorem](erdos25_rational_anchor_polynomial_exceptions_erdos_20261210.md), replace the restriction that high nonordinary coordinates have depth at least two by the following mixed allowance: every high first-power exception has a specified witnessing packet encompassing it, whose modulus divides the actual rule modulus and whose labels the rule matches. Assume the witnessing packet family has the uniform overlap certificate and a.s. finitely many packets are realized. Trim rules using a witness outside a finite bank, using the fractional cover. The finitely many retained packet supports can be absorbed into the prime bank. The same polynomial root argument pays for unpaired deep exceptions and for near-zero mass at large depth at each fixed prime. The finite-tag rational-anchor argument completes the density proof. No bound on the number of exceptional primes in a single witnessing packet is required here.

## 3. Exact CRT example separating this from fixed-size subpackets

There are unbounded-arity CRT packets with compatible-gcd cost at most one, a.s. finitely many realizations, and **no** arbitrarily cheap tail covers restricted to subpackets of any one fixed arity. Residues here are arbitrary; this example is not claimed to come from the roots of a fixed polynomial.

For each \(j\), choose a disjoint bank of \(2j+1\) distinct primes in \([P_j,2^{2j+1}P_j]\), possible by Bertrand's postulate. Let their product be \(M_j\). Choose a multiset of \(N_j\) uniformly sampled residue vectors modulo \(M_j\). For each face specifying at most \(j\) prime coordinates, of modulus \(d\), its sampled fraction has mean \(1/d\). Choose \(N_j=\lceil 20\,d_{\max}\log(2M_j\,2^{2j+1})\rceil\), where \(d_{\max}\) is the product of the largest \(j\) primes in the bank. The multiplicative Chernoff bound for a binomial count, and a union bound over at most \(2^{2j+1}M_j\) faces, show that there exists a choice whose sampled fraction on every such face is at most \(2/d\). This uses finite sampling only to prove existence. Take \(P_j\) so large that \(N_j/M_j\le 2^{-j}\), which is possible since \(M_j\ge P_j^{2j+1}\) and \(d_{\max}\le (2^{2j+1}P_j)^j\).

Make one packet per distinct sampled residue modulo \(M_j\), and use the empirical probability law retaining multiplicities as a dual witness on that bank. Packets in the same bank are disjoint; packets from different banks have gcd 1. The only needed nontrivial face is each packet itself, with weight \(M_j-1\), so \(K\le1\). The union mass in bank \(j\) is at most \(2^{-j}\); Borel–Cantelli gives a.s. finitely many realized packets. For any fractional cover of that bank using faces of arity \(\le j\), integrating the covering constraint against the empirical law gives \(1\le2\sum_F x_F/d_F\). Therefore a tail with intact banks of arbitrary large \(j\) cannot have cheap covers using any fixed arity. Allowing larger faces restores vanishing cost (the full packets themselves cost at most \(2^{-j}\) in a bank).

## Transfer ledger

Anchor: diagonal/overlap CRT covariance and positive fractional covering. Niche: [the activated coarse-cover tail](erdos25_activated_coarse_cover_tail_erdos_20261210.md) explains why a rule must keep its original activation when coarse constraints are charged. Wildcard: the current higher-arity counterexamples distinguish a few locally witnessed labels from the ability to price them together. Sparse compatible gcds repair only a particular weighted-covariance failure, not the unrestricted arithmetic problem.
