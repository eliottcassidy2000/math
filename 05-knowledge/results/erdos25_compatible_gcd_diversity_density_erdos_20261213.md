# Erdős #25 under bounded compatible gcd diversity

**Restricted result.** Consider distinct moduli \(m_i\), one forbidden residue \(a_i\bmod m_i\) each and arbitrary delays \(T_i\ge m_i\). Set
\[
 F_i=\left|\{\gcd(m_i,m_j): a_i\equiv a_j\pmod{\gcd(m_i,m_j)}\}\right|,
\]
including \(j=i\). If \(\sup_i F_i\le F<\infty\), the delayed survivor set has logarithmic density equal to its unactivated profinite Haar survivor mass. If additionally the set of physical moduli has natural density zero, the survivor has **natural density** with the same value. No bound is imposed on the number of prime factors, their powers, or the magnitude of a shared modulus. The condition is on **actual compatible overlap labels**, not arbitrary divisors or the degree in a support graph. This does not solve [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25).

## Condition the arithmetic without increasing the overlap budget

Fix a finite prefix of rules and let \(P\) be their lcm. On an accepted prefix class \(z\bmod P\), each compatible retained rule becomes one congruence on the remaining integer parameter in \(n=z+P u\), with modulus \(q_i=m_i/\gcd(m_i,P)\). Each normalized compatible pair was compatible before projecting. Its reduced gcd is
\[
 g'=\gcd(q_i,q_j)=\gcd(m_i,m_j)/\gcd(P,m_i,m_j).
\]
This is the elementary exponent identity \(\min((a-b)_+,(c-b)_+)=(\min(a,c)-b)_+\). In particular each projected rule still has at most \(F_i\) distinct compatible gcds, even when the shared and private factorizations overlap.

For a finite family of retained rules in the accepted class, assign every actual integer hit to a single witness rule. Give those assigned integers normalized masses \(c_i\ge0\), using \(P/H_X\) times their harmonic weights for the logarithmic proof, and \(P/X\) times their counts for the natural proof. On the conditional Haar space let \(Z=\sum_i c_i q_i \mathbf1_{C_i}\), where \(C_i\) is the projected rule. Its mean is \(\alpha=\sum c_i\); it is supported on the retained union of conditional Haar measure \(\beta\).

## Charge only actual pair faces, including self-faces

For a projected rule \(i\), give it a mark \(d\) **only** if \(d\) is its gcd with some compatible projected rule in the retained family, including itself. Its face at that mark is the unique class mod \(d\) containing \(C_i\). For a face \(A\) of modulus \(d_A\), let \(S_A\) sum \(c_i\) over the rules *marked* at this face. Mere containment of \(C_i\) in a face used by a different pair is **not** a reason to add \(c_i\) there. In particular
\[
 \sum_A S_A\le \sum_i F_i c_i\le F\alpha.
\]
On expansion every compatible pair contributes exactly \(c_ic_j\gcd(q_i,q_j)\) to \(\mathbb E Z^2\), and its own gcd face is incident to both rules. All charges are nonnegative, so
\[
 \alpha^2\le \beta\mathbb E Z^2
       \le \beta\sum_A d_A S_A^2.
\]
The switch from all divisor faces to actual compatible pair faces is essential. This is a refinement of the [divisor-face second moment](https://erdosproblems.ai/wiki/research/erdos_25/bounded_prime_rank) and the [earlier tight-face arithmetic certificate](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/erdos25_bounded_residual_rank_tight_face_certificate_erdos_20261212.md): no rank bound and no cover of unrelated faces are needed. Overcounting when a pair shares other marked faces is harmless.

### Logarithmic density, with no sparsity requirement

All the integers assigned to rows incident to \(A\) are distinct, in one arithmetic progression with step \(P d_A\), and at least \(d_A\), because each original activated modulus is at least \(d_A\). Their harmonic sum through \(X\) is at most \(1/d_A+H_X/(P d_A)\): bound the first term by \(1/d_A\), and bound each subsequent term by the reciprocal of the corresponding positive multiple of \(P d_A\). Thus
\[
 d_A S_A\le 1+P/H_X,\qquad
 \alpha \le (1+P/H_X) F\beta.
\]
Use this at fixed \(P\) and \(X\to\infty\), summing over accepted prefix classes and dividing by \(P\). The right-side \(\beta\) can be enlarged to the Haar union of the whole tail on each such class. The periodic and actual delayed prefix survivors differ at only finitely many integers; the delayed prefix density is the corresponding Haar value. The remaining upper logarithmic tail error is at most \(F\) times the Haar measure of the part of the full union outside the prefix. That measure tends to zero by continuity from below. The lower bound is finite-prefix periodicity. Apply this to exclusions and take complements.

### Natural density with a sparse physical modulus board

Write \(N(X)=|\{i:m_i\le X\}|\). If \(N(X)=o(X)\), take \(\rho_X\to\infty\) so slowly that \(\rho_X N(X)/X\to0\). Rules with \(m_i>X/\rho_X\) cost at most
\[
 \sum_{X/\rho_X<m_i\le X}1/m_i\le \rho_X N(X)/X=o(1)
\]
in normalized counts: activation at or beyond \(m_i\) excludes the zero-index occurrence, so each contributes at most \(X/m_i\). For retained rows every marked face satisfies \(d_A\le X/\rho_X\); the counting endpoint for a step-\(P d_A\) progression gives \(d_A S_A\le1+P/\rho_X\). Use the same prefix and then tail argument. The \(o(1)\) conditions only need \(P\) fixed for each prefix; no growing lcm estimate is being assumed.

## Scope, example and transfer

Choose disjoint squarefree cores \(d_j\), using \(j\) distinct odd primes each, with \(\sum 1/d_j<\infty\). Reserve disjoint prime pools \(L_j\) with \(\sum_{\ell\in L_j}1/\ell=\infty\), away from the cores. Use every modulus \(2d_j\ell\), permitting arbitrary residue labels. For each rule the only possible gcds are its own modulus, \(2d_j\), and \(2\). Thus \(F\le3\) although the exponent-one rank is unbounded even after deleting a summable-reciprocal family. If the labels are all zero the survivor mass is \(1/2+(1/2)\prod_j(1-1/d_j)\), so the conclusion is not merely a zero-Haar case. The physical moduli have density zero: finitely many head pools have sparse prime scales, and the tail is contained in multiples of the \(2d_j\), whose upper counting density is at most their reciprocal tail. This example is also amenable to known thin-core methods; it illustrates the rank separation, not exclusive prior inaccessibility.

The [shared-chart mass cuts](https://github.com/eliottcassidy2000/math/commit/fe0f26063491f6523f6920886f69af0a8eb72d2b) and [March tournament poisoning graph](https://github.com/eliottcassidy2000/math/commit/37aa4c3eb503542c4ff91709f119918c8ab37970) motivate charging a marked intersection only where it occurs. Here a rule can belong to many larger unmarked cylinders, but counting them as compatible interfaces would erase the bound. A general system can have arbitrarily many realized gcds per rule; neither the density theorem nor this bookkeeping bounds such a system's weighted late exposure.
