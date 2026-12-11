# Erdős #25: bounded-rank saturation is equivalent to a divisor-cover condition

**PROVED**, using the nonuniform expectation-threshold theorem. For a set \(D\) of distinct moduli \(m>1\), call a set \(C\) of integers \(d>1\) a *divisor cover* if every \(m\in D\) is divisible by some \(d\in C\). If the number of distinct prime factors of the **squarefree** moduli in \(D\) is uniformly bounded, the following are equivalent:

1. The activated excluded union has natural density one for **all** residue assignments.
2. The Haar union of zero multiples of \(D\) has full measure.
3. There is no divisor cover \(C\) with \(\sum_{d\in C}1/d<\infty\).

There is an explicit unbounded-rank family with no such divisor cover but with centered Haar union of measure less than \(1/2\). Thus the rank hypothesis cannot just be erased from this test. The obstruction is to a saturation criterion, not a counterexample to [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25).

## 1. A countable weighted-hypergraph consequence of Park–Vondrák

Let \(\mathcal H\) be a countable family of nonempty finite subsets of a countable set of vertices, with all edge sizes \(\le r<\infty\). Retain vertices independently with probabilities \(0<w_x\le1/2\), and write \(w(S)=\prod_{x\in S}w_x\). Then there is positive probability of no retained edge if and only if there is a countable family \(\mathcal G\) of nonempty sets with
\[
 \sum_{S\in\mathcal G}w(S)<\infty,\qquad
 \text{each }E\in\mathcal H\text{ contains some }S\in\mathcal G. \tag{1}
\]
This extends the [elementary pair case](erdos25_semiprime_graph_saturation_and_relative_compression_erdos_20261211.md).

For the forward direction, enumerate the vertices and use the subhypergraph with all edges disjoint from the first \(J\) vertices. The event that a retained edge exists in every one of these tails is a tail event. Positive survival in the full graph makes its probability less than one, so the independent zero-one law implies that the tail edge probabilities tend to zero. Choose \(J\) with tail probability at most \(1/2\).

For any finite family of edges of that tail, apply [Park–Vondrák, Theorem 1](https://arxiv.org/pdf/2306.12576), with \(L=4\lfloor\log_2(2r)\rfloor+7\) and \(q_x=1-(1-w_x)^{1/L}\). In their notation the boosted retention is exactly \(w_x\). The contrapositive gives a cover of \(q\)-cost at most \(1/2\). The cover contains no empty set, and useless sets not contained in an edge can be removed, so its members have size \(\le r\). Since \(q_x\ge w_x/L\), the cover has \(w\)-cost at most \(L^r/2\). The inequality follows, for example, from \(s\mapsto1-(1-s)^{1/L}\) being convex on \([0,1)\) with initial slope \(1/L\).

Pass to a whole-tail cover by a diagonal subsequence over the countably many candidate nonempty subsets. For each fixed edge there are only finitely many candidate witnesses inside it, so it remains covered after taking the limit; the nonnegative total cost stays bounded by \(L^r/2\). Restore the deleted vertices as singleton witnesses, of finite extra cost. This proves (1). Conversely, if (1) holds, choose finitely many cover sets so the sum of the remaining weights is below \(1/2\). Force all vertices of the finitely many chosen sets absent, an event of positive probability. This cannot increase any remaining witness probability, and a union bound leaves positive probability of avoiding the entire cover.

## 2. Arithmetic translation

For squarefree \(D\) of rank \(\le r\) use independent prime retention \(w_p=1/p\) and hyperedges equal to the supports of the moduli. A nonempty subset \(S\) covering an edge maps to the divisor \(\prod_{p\in S}p\), with cost \(w(S)\) its reciprocal. Conversely a useful divisor cover for a squarefree family is itself squarefree and gives exactly such subsets. Thus (1) is equivalent to a finite-reciprocal divisor cover. The same conclusion for bounded total exponent \(\Omega(m)\) can also be seen by independent Bernoulli layers: replace \(\{v_p\ge a\}\) by the event that the first \(a\) independent \(1/p\)-bits all succeed. A chosen subset of layers has cost \(1/\prod_p p^{b_p}\), where \(b_p\) counts its layers at \(p\), and that integer divides any modulus covered by the subset.

For the stated, broader hypothesis, all nonsquarefree moduli are already covered by \(\{p^2:p\text{ prime}\}\), of finite reciprocal cost. If the squarefree part is not Haar-full, the whole family cannot become Haar-full merely by adding nonsquarefree moduli: condition on all \(p\)-adic valuations being \(\le1\), an event of positive probability \(\prod_p(1-p^{-2})\). The prime divisibility bits then remain independent and their probabilities fall from \(1/p\) to \(1/(p+1)\). Thus the probability of surviving the squarefree part cannot decrease, and every nonsquarefree modulus is absent. This proves equivalence of (2) and (3). To transfer (2) to every residue assignment use the [relative-prime compression argument](erdos25_semiprime_graph_saturation_and_relative_compression_erdos_20261211.md), with no core primes: centered residues minimize Haar union, and finite periodic prefixes have the same asymptotic density after activation. Conversely if the centered Haar union is not full, the zero-residue assignment cannot have natural density one by the [Davenport–Erdős logarithmic density theorem](https://www.renyi.hu/~p_erdos/1936-04.pdf). This proves (1)–(3) in the theorem statement.

## 3. A rank-free obstruction built from prime perfect-matching banks

For each selected integer \(n\ge8\), use the \(n^2\) cells of an \(n\)-by-\(n\) bipartite board. Assign each cell \(e\) a finite bank \(P_e\) of primes of reciprocal sum \(s_e\in[3/n,4/n]\), disjoint across cells and boards. This is possible by the divergence of prime reciprocals, taking primes individually \(>n\) and stopping when the running sum reaches \(3/n\). Include as moduli all squarefree products of one prime from each cell of any perfect matching of the board.

The centered Haar union for this board is the event that the cells having at least one retained prime contain a perfect matching. A cell occurs with probability at most \(4/n\), independently across cells. A row is empty with probability at least \((1-4/n)^n\ge e^{-8}\), independently across rows. Thus the board's union has measure at most \((1-e^{-8})^n\). Choose increasing \(n_j\) so that the sum of these upper bounds is below \(1/2\).

Yet every divisor cover of one board costs at least one. To see this, sample a uniform perfect matching, then in each matching cell sample a prime \(p\in P_e\) independently with probability \((1/p)/s_e\). Any useful nontrivial divisor \(d\) of a sampled modulus prescribes \(k\ge1\) cell/prime choices on a partial matching. Its chance of dividing the random modulus is at most
\[
 \frac{1}{(n)_k}\left(\frac n3\right)^k\frac1d\le \frac1d ,
\]
because the geometric mean of the \(k\) largest factors of \(n!\) is at least \((n!)^{1/n}\ge n/e\). A cover must hit every sampled modulus, so the union bound forces reciprocal cost at least one. No nontrivial divisor is useful on two boards since the prime banks are disjoint. Summing the cost over boards proves the claimed obstruction.

The board construction has logarithmic density on the zero-phase side by the multiples theorem. It only demonstrates that unbounded-rank saturation cannot be inferred from the absence of a finite divisor cover.

## Concurrent related result

[Gauss's bounded-GCD-branching criterion](05-knowledge/results/gauss_erdos25_divisor_gcd_branching_saturation_20261211.md) obtains the same saturation equivalence under a different hypothesis, without bounding the prime rank and with prime powers allowed. The examples in §3 accordingly have unbounded GCD branching: within one board fix a matching and vary independently the chosen primes in its cells; the overlaps with a given modulus realize all subproducts of its matching primes. This is a check on the scope of the obstruction, not an obstruction to the bounded-GCD-branching theorem.
