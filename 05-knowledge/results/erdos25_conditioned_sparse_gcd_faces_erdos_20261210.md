# Erdős #25: sparse compatible gcd faces survive periodic conditioning

**PROVED, deterministic sufficient condition.** For the activated classes \(C_i=[a_i]_{m_i}\) of [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25), let \(G_i\) be the gcd values \(\gcd(m_i,m_j)\) from all classes compatible with \(C_i\), including \(j=i\). If \(\sup_i|G_i|<\infty\), the activated union has logarithmic density equal to its unactivated Haar mass. The moduli can have unboundedly many prime factors occurring to exponent one. More generally a uniformly bounded weighted overlap certificate as below suffices.

This adapts the [divisor-face second moment in the bounded-prime-rank proof](https://erdosproblems.ai/wiki/research/erdos_25/bounded_prime_rank). The new condition reads actual compatible gcds rather than all divisors; the key extra step is that this sparse overlap bill survives conditioning on an arbitrary fixed periodic set.

## 1. A finite weighted overlap certificate

A face \(F=[b]_d\) assigned to a rule is a tagged divisor cylinder containing its full cylinder, with \(d\mid m_i\). Give each face a nonnegative weight \(w_F\), and let rule \(i\) use a finite list \(\mathcal F_i\). Identical cylinders may have separately labeled face copies. Require

\[
 \sum_{F\in\mathcal F_i\cap\mathcal F_j} w_F\ \ge\ \gcd(m_i,m_j)
 \quad\text{if } C_i\cap C_j\ne\varnothing,
 \qquad
 \sum_{F\in\mathcal F_i}w_F/d_F\ \le\ K .
\]

The diagonal \(i=j\) is included. For the stated sparse-gcd criterion, use one global copy of each face, weight it by \(d_F\), and assign \(i\) the faces \([a_i]_d\) with \(d\in G_i\). A compatible pair contributes its exact gcd face on both lists. This gives \(K=\sup_i |G_i|\); incompatible pairs do not require any overlap certificate.

Consider a finite subsystem and allow its laws to activate as early as \(n\ge m_i/L\) for a common fixed \(L\ge1\). Assign each actually hit integer to one active witness, and write \(c_i\) for the normalized harmonic weight assigned to \(i\) through \(X\), with \(\alpha=\sum_i c_i\). For each face let \(S_F=\sum_{i:F\in\mathcal F_i}c_i\). All its assigned integers are in one class modulo \(d_F\) and at least \(d_F/L\). Below \(d_F\) there is at most one such integer, costing at most \(L/d_F\); the rest cost at most \(H_X/d_F\) before normalization. Hence \(S_F\le(1+L/H_X)/d_F\).

On Haar space put \(Z=\sum_i m_i c_i 1_{C_i}\), and let \(\beta\) be the Haar mass of the union. Its mean is \(\alpha\); compatible pair intersections have their usual CRT mass \(1/\operatorname{lcm}(m_i,m_j)\). Consequently
\[
 \mathbf E Z^2
 \le \sum_F w_F S_F^2
 \le (1+L/H_X)\sum_F (w_F/d_F)S_F
 \le (1+L/H_X)K\alpha.
\]
Cauchy–Schwarz on the support of \(Z\) gives \(\alpha\le(1+L/H_X)K\beta\). The bound is uniform in the finite subsystem. It extends at each finite cutoff to infinite systems with locally finite active moduli, by dropping inactive rules.

## 2. Pass the weights through a fixed residue class

Restrict the original system to \(n=b+Mt\), \(0\le b<M\), ignoring \(t=0\). A rule compatible with this residue becomes one class in \(t\) of modulus \(m_i'=m_i/(m_i,M)\); a face of modulus \(d\) becomes a face of modulus \(d'=d/(d,M)\). Keep its original label and use weight
\[
 w'_F=w_F/(d_F,M).
\]
The bill \(w'_F/d'_F=w_F/d_F\) is unchanged. Do not merge different labeled faces merely because they coincide in the quotient. Every rule retains its own list of original labels.

For a compatible pair in \(t\), write \(g=\gcd(m_i,m_j)\). The old pair was compatible, and its new gcd is \(g'=g/(g,M)\). Every shared face has \(d_F\mid g\), so
\[
 \sum_{F\in\mathcal F_i\cap\mathcal F_j}w'_F
 \ \ge\ \frac1{(g,M)}\sum_{F\in\mathcal F_i\cap\mathcal F_j}w_F
 \ \ge\ g'.
\]
Thus the same maximum bill \(K\) works in every slice, irrespective of its period. The new activation may be earlier than \(m_i'\), but \(b+Mt\ge m_i\) implies \(t+1\ge m_i/M\) and hence \(t\ge m_i'/(2M)\) for positive \(t\). Take \(L=2M\) in the finite bound. This is why the harmonic result is clean: the earlier start costs only \(2M/H_X\) before taking the limit for fixed \(M\).

Harmonic averages along the residue class correspond to those in \(t\) times \(1/M\), with summable error in replacing \(1/(b+Mt)\) by \(1/(Mt)\) and logarithmically equivalent normalizers. Haar measure on the slice likewise is \(1/M\) times the quotient Haar measure. Summing over any fixed periodic \(W\) gives
\[
 \overline{\operatorname{ld}}(B\cap W)\ \le\ K\,\mu(U\cap W),
\]
where \(B\) is the activated union and \(U\) its full profinite union.

Take \(W\) to be the complement of a finite prefix union \(U_N\). Above a fixed initial segment, all points of that prefix really are activated. The excess over the prefix therefore has upper logarithmic density at most \(K\mu(U\setminus U_N)\to0\). Finite prefix densities tend upward to \(\mu(U)\), proving deterministic logarithmic density. This argument does not assert a corresponding natural-density result for this certificate.

## 3. Scope checks

* This contains bounded \(\Omega\), but no novelty is claimed for that case or for bounded numbers of first-power prime factors, for which [natural density is already known](https://erdosproblems.ai/wiki/research/erdos_25/squarefull_kernel_truncation).
* A genuinely different carrier: take disjoint squarefree cores \(D_k\) with \(k\) prime factors, and disjoint prime bags \(P_k\) outside all cores with divergent reciprocal sums. Use \(m=D_k p\) for \(p\in P_k\) with arbitrary singleton residues. Every gcd list is contained in \(\{1,D_k,m\}\), though the first-power rank is unbounded and even each bag's reciprocal-modulus sum diverges. The congruence labels need not share any rational anchor.
* Uniformity in \(K\) matters: a nested chain \(m_i=2^i\) with compatible labels has increasingly many gcd values, yet may have density for trivial reasons. This certificate is sufficient, not necessary. No arbitrary finite-family moment bound follows merely from activation.

## Transfer ledger

Anchor: the tagged divisor-capacity second moment, with credit to the bounded-rank note above. Niche: the [Euclid-offset conditioning chart](session107_quasirandom_arithmetic_20261029/README.md) keeps residue and factor marks together when changing coordinates. Wildcards: the recent hub/edge budgets and the Artin/Frobenius examples separate within-face costs from what a collapsed comparison loses. The new algebraic step is transporting the weights and the face labels together; we do not infer an arithmetic statement from the shape of a graph. Unrestricted #25 stays open.
