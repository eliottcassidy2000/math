# Composite commuting Hamilton orbits: witness size depends only on the number of primes

The [prime-order commuting-orbit theorem](https://github.com/eliottcassidy2000/math/commit/9351a0a02a33e3e8c9745eb8dba396327318329e) gives a sharp two- or three-orbit witness. For an arbitrary composite order \(m\), there is still a bound independent of \(m\), the orbit count, and the voltage group, once the number \(\omega(m)\) of distinct prime divisors is fixed.

**Theorem.** In the same commuting-orbit setup, replace the prime orbit order by any \(m\ge2\). If some allowed Hamilton choice escapes a subgroup \(H\) of the abelian voltage group, an escaping choice exists changing at most \(B_{\omega(m)+1}\) orbits. It can use precisely the alternatives of a given successful choice on a subset of its orbits. Here
\[
 B_0=1,\qquad B_c=c\,B_{c-1}(B_{c-1}+1).
\]
In particular \(B_1=2\), \(B_2=12\), \(B_3=468\), \(B_4=877968\). This is an existence bound, not claimed sharp. Cayley examples force at least \(2r+1\) changes for \(r=\omega(m)\), and a specific three-prime Cayley example already needs nine, exceeding \(2r+1\).

This is a structured [Lovász](https://conjectures.io/problems/fulloldproblemscatalog-lovaszhamiltonpath-conjecture) post-tour result, not a theorem that arbitrary vertex-transitive graphs admit the required orbit action.

## A mixed-group avoidance lemma

In a sequence of \(B_c\) vectors in \(G_1\times\cdots\times G_c\), for abelian groups \(G_j\) and targets \(b_j\in G_j\setminus\{0\}\), some **nonempty** subcollection has sum different from \(b_j\) in every coordinate. Groups and orders can differ.

Induct on \(c\); the assertion for \(c=0\) needs just one vector. Write \(T=B_{c-1}\). If no singleton succeeds, assign every vector one coordinate where it equals the forbidden target. At least \(T(T+1)\) vectors share an assigned coordinate, say \(j\), and hence equal \(b_j\) there. Pick an integer \(2\le L\le T+1\) for which
\[
 kL b_j\ne b_j\qquad(1\le k\le T).
\]
If the order of \(b_j\) is at most \(T+1\), use that order for \(L\); if infinite, take \(L=2\). Otherwise the \(T\) candidates \(2,\ldots,T+1\) are distinct modulo the order. The equation \(1L=1\) excludes none. For each \(k=2,\ldots,T\), \(kL=1\) modulo the order excludes at most one residue (none if \(k\) is not invertible). There is a surviving \(L\).

Make \(T\) disjoint blocks of \(L\) vectors from the chosen coordinate class. Apply the induction hypothesis to their block sums on the other \(c-1\) coordinates. The nonempty set of selected blocks avoids those targets and uses between one and \(T\) blocks, so their union also avoids \(b_j\). No common characteristic, random-prime hypothesis, or Ramsey extraction is needed.

## Apply the lemma to deletions from a successful tour

As before, the centralizer of the base Hamilton successor \(C\) consists of its powers. On the \(\mathbb Z/(mn)\) clock, an order-\(m\) action generates \(\langle C^n\rangle\). Its base orbits are classes mod \(n\), and choosing an exponent \(a_i\) on orbit \(i\) gives return after one orbit lap \(x\mapsto x+n(1+\sum a_i)\). It is Hamilton exactly when \(1+\sum a_i\) is a unit modulo \(m\).

Reduce abelian voltage marks modulo \(H\), with the base inside \(H\). Choose an inclusion-minimal escaping subset \(S\) of the alternatives in a successful run. Let \(V=\sum_{i\in S}w_i\ne0\) and \(b_p=1+\sum_{i\in S}a_i\bmod p\ne0\) for primes \(p\mid m\). A deletion \(U\subset S\) leaves a successful tour if
\[
 \sum_{i\in U}w_i\ne V,\qquad
 \sum_{i\in U}a_i\not\equiv b_p\pmod p\quad\text{for every }p\mid m .
\]
These are exactly \(r+1\) forbidden nonzero targets on additive groups. If \(|S|>B_{r+1}\), take a pool of \(B_{r+1}\) of its orbits and use the lemma with vectors \((w_i,(a_i\bmod p)_{p\mid m})\). The resulting proper nonempty deletion contradicts minimality. This proves the bound, allowing arbitrary prime powers in \(m\). A composite return fails at a prime, not at a full prime-power residue; this distinction is the source of the parameter \(\omega(m)\).

## Cayley lower bounds and a three-prime example

For \(r\ge1\) choose distinct odd primes \(p_j>2r+1\), \(j=1,\ldots,r\), set \(m=\prod p_j\), and take \(n=2r+1\). By CRT choose \(a\) with
\[
 a(2j-1)\equiv-1\pmod {p_j}.
\]
It is a unit modulo \(m\). Use the directed Cayley base on \(\mathbb Z/(mn)\) with steps \(1\) and \(1+na\), giving the second step voltage \(1\) in \(\mathbb Z/2\) and the first step zero. Selecting \(k\) orbit switches has voltage \(k\bmod2\), because each orbit has odd size \(m\). All smaller odd \(k\) are illegal at the corresponding prime, and all even \(k\) have zero voltage. At \(k=2r+1\) every prime gives a nonzero return, so all \(2r+1\) switches escape.

The two successor maps also exhaust the directed cycle covers as whole-orbit choices, not just on paper: after composing with the inverse base, each orbit is one \(m\)-cycle of alternative images (since \(a\) is a unit), so taking the alternative at one tail forces it at every tail of that orbit. The marked deck lift is again Cayley, on \(\mathbb Z/(mn)\times\mathbb Z/2\).

Small primes can force more. Use \(m=105\), \(n=9\), and \(a=53\). The forbidden counts are \(k\equiv1\pmod3\), \(k\equiv3\pmod5\), \(k\equiv5\pmod7\). These kill the odd counts \(1,3,5,7\), while \(1+53\cdot9=478\) is a unit mod \(105\). Exactly nine orbit changes are required on this Cayley example. It has \(945\) base vertices and \(1890\) lift vertices. In general, the uniform mark-one examples reduce to finding the first odd integer avoiding the chosen nonzero residue at each prime; this explains why merely counting distinct primes does not give the linear bound \(2r+1\).

## Archive transfers

* [March's Ramsey and matroid survey](https://github.com/eliottcassidy2000/math/commit/d419784694abcc382728d99f8427e1dfb049727e) suggested coloring failures by their cause. Full homogeneous-subset extraction is unnecessary: a common singleton cause suffices to form the induction blocks.
* [July's support-filtration ladder and index correction](https://github.com/eliottcassidy2000/math/commit/990a70b05982e3442a2c0814d2969b80f9760e67) suggested verifying the indexing against the return itself. The obstruction in the deletion view is the full successful return \(b_p\), not the exponent \(-1\) from the forward view.
* [October's Ramsey port-restriction audit](https://github.com/eliottcassidy2000/math/commit/25626f02207500a2abb897049456d82bb63f1ece) shows why average interface data cannot replace literal compatibility. Here every selected block must avoid a specified value in each actual coordinate; neither average voltage nor average coverage would certify that.

The next quantitative target is narrowing the gap between the block bound and the actual residue-cover examples, especially for two distinct primes.
