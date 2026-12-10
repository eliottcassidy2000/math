# Erdős #25: numerical clocks beat divisor carriers

**Proved.** There are distinct squarefree activated moduli, with two shared coordinate blocks and one private prime per rule, such that:

1. The reciprocal-modulus sum diverges, and the activated union has natural density equal to its Haar union. The density can be arbitrarily small and positive.
2. The common-face width is finite Haar-almost everywhere, but is unbounded in every nonempty open set.
3. Deleting a family covered by **divisor carriers** of total cost strictly less than \(1\) cannot make the remaining width locally bounded anywhere. Nevertheless the entire Haar error of deleting all sufficiently late packets can be covered by **clocked periodic carriers** at arbitrarily small cost.

Here a divisor carrier is a single residue modulo \(b\) containing an assigned original congruence of modulus \(q\), with \(b\mid q\); its cost is \(1/b\). Width counts distinct incomparable shared-face cylinders through an address. This is a strict limitation of the [divisor trimming criterion](erdos25_crossing_width_failure_locus_erdos_20261210.md), not a refutation or a general solution of [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25).

## Periods need not divide the original moduli

A clocked periodic carrier consists of a period \(M\), a set of allowed residues \(V\bmod M\), and a clock \(T\ge M\). Assign a rule to it only if its residue class is contained in the periodic set \(V\) and its activation is at least \(T\). Then its contribution, and indeed the contribution of *every* rule assigned to this carrier, is at most \(N|V|/M\) up to \(N\): a residue after \(M\) contributes at most \(N/M\). Its Haar contribution is also at most \(|V|/M\). Therefore finite or countable collections of clocked carriers with summed cost tending to zero give the same density approximation as divisor trimming. No divisibility of \(M\) into the assigned moduli is required; containment is in the union of its residues, not necessarily in any one residue.

## Product construction and density

At stage \(j\) use \(d_j\) new pairs of distinct odd primes \((p_i,r_i)\), no prime reused by another stage. Put the first arm of each pair into the first common coordinate block and the second arm into the second. At a prime \(p\), choose a set \(A_p\) of \((p+1)/2\) residues. Let \(V_j\) be the simultaneous conditions
\[
           x_{p_i}\in A_{p_i}\quad\text{or}\quad x_{r_i}\in A_{r_i}
                \quad(1\le i\le d_j).
\]
Its CRT period \(M_j\) is the product of all \(2d_j\) primes. Its Haar measure \(v_j\) is the product of the one-pair success probabilities, each at most \(8/9\). Choose \(d_j\to\infty\) so that \(0<\sum_j v_j<\varepsilon\).

A tag of stage \(j\) is one specified allowed residue on **exactly one** arm of every pair. The union of all tags is precisely \(V_j\). For each tag \(C\) of modulus \(m_C\), use one original rule for each private prime \(\ell\) in its own infinite reciprocal-divergent set: the tag and one chosen residue at \(\ell\), modulus \(q=m_C\ell\). Take the private sets mutually disjoint and disjoint from all common primes, with \(\ell>M_j\) for this tag. This is possible by partitioning a spare set with divergent prime reciprocal sum into divergent subsets and then discarding a finite beginning from each. All original moduli are distinct and squarefree. The private factors give Haar coverage of \(C\) up to a null set by CRT, and finite subsets of rules approximate this coverage monotonically. The reciprocal sum diverges even for one tag.

All rules in stage \(j\) have \(q>M_j\), and their residue classes lie in \(V_j\), so the whole stage is covered by the single clocked periodic carrier \((M_j,V_j,M_j)\) of cost \(v_j\). Finite stages have natural density equal to their Haar union by the finite original-rule lower bound and the periodic \(V_j\) upper bound. The tail price \(\sum_{j>J} v_j\) is uniform at every cutoff. Disjoint stage prime sets give the density \(1-\prod_j(1-v_j)\), between zero and \(\varepsilon\). Almost every address belongs to finitely many \(V_j\), so matches only finitely many distinct tags and has finite width.

## Why divisor trimming cannot restore local boundedness

Fix a stage, and pick a random tag by choosing each arm fairly and then its residue uniformly from \(A_p\). For any fixed congruence carrier modulo \(b\), the probability that it contains the random tag (equivalently, \(b\mid m_C\) and the specified residues agree) is at most \(1/b\). If the carrier requires primes not chosen by a tag, or both arms of a pair, the corresponding probability is zero; otherwise independence multiplies the factors \(1/(2|A_p|)\le1/p\). Non-squarefree \(b\) cannot divide a tag modulus.

Suppose the whole family of deleted rules is charged to divisor carriers of sum at most \(\eta<1\). If a tag vanishes entirely, some charged carrier must contain its core cylinder. Otherwise every carrier assigned to its deleted rules has to involve the private prime \(\ell\) of the corresponding rule. These are distinct carriers for distinct \(\ell\); their costs total at least \(\sum_\ell 1/(m_C\ell)=\infty\). Thus the probability that a random tag vanishes is at most \(\eta\) by the preceding one-carrier bound. Counting distinct tags (not their private copies) is essential here.

Now independently choose one allowed residue on **both arms** of every pair, giving a common-face address. For each of the \(2^{d_j}\) arm selections, read off its tag at this address. The expected number of tags that did not vanish is at least \((1-\eta)2^{d_j}\), because the average over a uniform arm selection and this random address is exactly the random-tag law above. They are mutually incomparable: differing arm choices impose a prime in opposite directions. Some address therefore sees an antichain of at least that size after trimming. Any prescribed nonempty basic neighborhood fixes only finitely many primes, so it admits such an address from every sufficiently late stage. Consequently no neighborhood has bounded remaining width, although the tails are arbitrarily cheap when a carrier may use a full period with a numerical clock. The argument even gives the sharp divisor-carrier infimum \(1\) for making the local-width condition hold, since deleting everything using the period-one carrier costs \(1\).

The gap is an activation distinction: the private factor pays for the full test period numerically without supplying its missing common primes as divisors. A useful next step would be a clocked-carrier criterion derived from the rule geometry rather than from externally chosen large private factors.
