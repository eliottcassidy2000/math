# Erdős #25: an exact semiprime saturation test and its relative version

**PROVED restricted density-one characterization.** Suppose all moduli are \(pq\), for distinct primes \(p,q\), with one arbitrary residue per modulus. The activated **excluded** set has natural density one for every choice of residues if and only if the prime graph admits **no** vertex set \(A\) for which
\[
 \sum_{p\in A}\frac1p+
 \sum_{\substack{pq\text{ an edge}\\p,q\notin A}}\frac1{pq}<\infty. \tag{1}
\]
Thus one may pay either for removing a prime or for an edge left between unremoved primes. This diagnoses saturation for every residue assignment, not saturation for each individually selected assignment. It does not address logarithmic-density existence at arbitrary intermediate densities in [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25).

## 1. The weighted graph lemma

Let \(G\) be a countable simple graph. Retain vertices independently with probabilities \(0<w_v\le1/2\). There is positive probability of **no retained edge** if and only if some \(A\subseteq V(G)\) has
\[
  \sum_{v\in A}w_v+\sum_{uv\in E(G[V\setminus A])}w_u w_v<\infty. \tag{2}
\]
The nontrivial direction is that positive survival produces such a finite-cost certificate.

First work in a finite graph; write \(\lambda_v=\sum_{u\sim v} w_u\), call a vertex heavy if \(\lambda_v\ge1\), and call an edge light if both endpoints are not heavy. Let \(H\) be the heavy vertex set, and \(M\) the sum of \(w_u w_v\) over light edges. Choosing \(A=H\) gives
\[
 \Pr(\text{a retained edge})\le\min(1,w(H)+M),
 \qquad w(H)=\sum_{v\in H}w_v.
\]
Conversely, for the number \(X\) of retained light edges, \(\mathbb E X=M\). Disjoint edges are independent and sharing a vertex \(v\) costs at most \(w_v w_u w_{u'}\), so
\[
 \operatorname{Var}(X)\le M+\sum_{v\notin H} w_v
                         \left(\sum_{\substack{u\sim v\\u\notin H}}w_u\right)^2
 \le 3M .
\]
Consequently \(\Pr(X>0)\ge M/(M+3)\) when \(M>0\).

For heavy vertices, split the graph randomly into left and right, independently and equally for each vertex. Conditional on a given heavy vertex being on the left, its right-neighbor weight \(Z\) has mean \(\lambda_v/2\) and second moment at most \((\lambda_v^2+\lambda_v)/4\). By Paley–Zygmund it has \(Z\ge\lambda_v/4\) with probability bounded below by an absolute constant. This holds with another absolute constant already for vertices of degree-weight at least \(1/2\). Hence there is a deterministic split in which left vertices with right-neighbor weight at least \(1/8\) have total weight at least \(c\,w(H)\). Reveal the left retention bits first. If any such left vertex is retained, choose the first. The unexposed right neighbors then contain a retained vertex with probability at least \(1-\exp(-1/8)\), uniformly, so
\[
 \Pr(\text{a retained edge})\ge c'\min(1,w(H)).
\]
In particular the finite graph probability is comparable to \(\min(1,w(H)+M)\) with absolute constants.

For a countable graph, delete the first \(J\) vertices in any enumeration and calculate its new heavy set and new light sum. If every such tail has either infinite heavy weight or infinite light sum, each tail has edge probability at least a common positive constant. For infinite heavy weight, take finitely many of the heavy vertices with arbitrarily large total weight and keep finitely many of their neighbors to reach degree-weight at least \(1/2\); the argument above then applies. For infinite light sum, use arbitrarily many light edges and the same variance bound. The event that there is a retained edge wholly beyond every \(J\) is a tail event, and it has probability one by the independent zero-one law. Thus positive survival implies a tail with both costs finite. Its heavy set, together with the deleted vertices, is a certificate in (2).

Conversely suppose (2) holds. The event that every vertex in \(A\) is absent has positive probability, since \(w_v\le1/2\) and \(\sum_{v\in A}w_v<\infty\). Conditional on this, all other vertices still have their original independent laws. Choose finitely many of the remaining edges so the sum for the other edges is below \(1/2\), and also forbid every endpoint of the finitely many chosen edges; this finite requirement has positive conditional probability and cannot increase any other edge probability. The union bound now leaves positive survival probability. This proves the lemma without requiring a finite vertex cover.

## 2. Transfer to arbitrary phases; keep a periodic guard fixed

For zero residues, the Haar model of the prime graph is exactly the independent graph model with \(w_p=1/p\): the event that the integer is a multiple of \(pq\) is the event that both prime bits are on. To transfer full Haar coverage to nonzero residues, use the product of \(p\)-adic Haar coordinates. Primewise compression is the usual observation in [compression and blocks](https://erdosproblems.ai/wiki/research/erdos_25/compression_and_blocks): for fixed values of every other coordinate, the surviving list of contributing balls has union measure at least the largest ball's measure; shifting those balls all to zero nests them and realizes that lower bound. Repeating coordinate by coordinate in a finite family shows the smallest Haar union for fixed moduli is attained by the all-zero system. Apply this to finite truncations and take the monotone limit.

If (1) fails for every \(A\), the centered Haar union is full, hence every phase assignment has finite periodic prefixes with measures tending to one. Each prefix differs from its activated version only at finitely many integers, so the activated union has lower natural density one. Conversely if (1) holds, the zero-residue set cannot have natural density one: the [Davenport–Erdős theorem](https://www.renyi.hu/~p_erdos/1936-04.pdf) gives its logarithmic density as the centered Haar measure, strictly below one. This proves the characterization.

The same coordinate proof gives a **sharp relative lower bound** with a fixed old guard, not an upper bound on harmonic exposure. Let \(R\) be measurable in a finite set \(\mathcal P\) of prime coordinates (for example the survivor of a fixed finite prefix). Hold fixed each new class's residue on its entire \(\mathcal P\)-part and let \(m_\perp\) be the complementary part of its modulus. At core state \(x\in R\), let \(D_x\) contain the \(m_\perp\) from all new classes matching \(x\) on their core parts. The minimum possible Haar measure of \(R\) hit by any of those new classes, over all choices of the outside residues, is
\[
 \int_R \mu_\perp\bigl(M(D_x)\bigr)\,d\mu_{\mathcal P}(x),
\]
where \(M(D_x)\) is the union of zero multiples on the outside coordinates. Compress only outside primes, leaving \(R\) untouched. Equality is achieved by taking all outside residues zero, and infinite unions follow by finite truncation. The semiprime criterion evaluates when an outside prime graph in a core fiber fills that fiber. This comparison does not preserve an activation window or license a moving-guard estimate.

## 3. Hostile and beyond-bounded-rank examples

The global edge sum alone is not the criterion. Take disjoint stars with center primes \(r_i\) such that \(\sum 1/r_i<\infty\); for each choose a separate finite leaf bank of reciprocal mass at least \(r_i\). The edge reciprocal sum diverges, but taking \(A\) to be all centers gives a finite certificate. In contrast a graph with uniformly bounded \(\lambda_v\) and divergent edge reciprocal sum has full Haar coverage: its edge-count variance is \(O(M)\) on every truncation, so the probability of no edge vanishes. These tests allow fully overlapping moduli without selecting a pairwise coprime subfamily of divergent weight.

The relative comparison also gives examples with unbounded prime rank. For each \(k\ge2\), take a disjoint finite bank of odd primes with reciprocal mass at least \(2k\), and include every product of exactly \(k\) distinct primes from that bank. In the centered model its block hits whenever at least \(k\) primes are retained, an event of probability \(1-O(1/k)\) by the variance bound for independent bits. Thus the canonical union has full Haar measure, so arbitrary residues again give activated natural density one. No fixed bounded-rank subfamily is infinite, and any pairwise coprime subfamily has summable reciprocals: assign each modulus its smallest prime \(p\), distinct across such a subfamily, and use \(1/m\le1/p^2\). Multiplying all moduli by 2 and taking all residues odd gives a proper relative example of this unbounded rank with arbitrary outside phases and natural density exactly \(1/2\) for the excluded set.
