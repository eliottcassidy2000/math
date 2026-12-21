# Two false physical reports turn into the broken-tetrahedron Turán problem

Extend the [one-wrong-read cap-three bank](./shannon-gilbreath-cap-three-one-wrong-physical-read.md) and its [exact adaptive continuation](./hardy-gilbreath-one-lie-exact-adaptive-physical-budget.md). This is only the single-spike binary-background gate model. Let the horizon be \(2^h\). A nonzero one-impulse tape is labeled by a subset \(C\subseteq[h]\), and the physical query at \(S\) replies \(1[S\subseteq C]\). The true zero tape need not be distinguished, because it survives every legal decoded tail. Each retained distinct impulse needs a distinct output; up to two adversarial wrong reports therefore require Hamming distance at least five on the selected no-reread query positions.

**Theorem.** For h≥3 the largest robust bank contains \(2^h-h-\binom h2\) impulses. Its banks consist exactly of all labels of size at least three, together with the empty label or with one chosen singleton. On any such maximal bank, the optimal number of fixed physical queries is
\[
 \left(\frac57+o(1)\right)\binom h3 .
\]
The exact extremal density follows from the [broken-tetrahedron theorem of Jeong, Park and Yang](https://hexagonmath.org/pdf/2612.01018v1), which has a public Lean formalization. The reduction itself holds independently as coefficient \(1-\pi(K_4^-)\). It makes no assertion about the adaptive two-error budget.

## Which impulses can be retained?

For full-query words the distance is \(2^{|C|}+2^{|D|}-2\cdot 2^{|C\cap D|}\). Distinct labels of size≥3 are mutually compatible, and the empty label or one singleton is compatible with all of them. Empty and singletons are mutually incompatible; a singleton conflicts with every two-set. Two compatible two-sets must be disjoint. If a bank uses b≥1 two-sets, it loses the empty label and all singletons, and loses the \(b(h-2)\) distinct three-sets containing one of its chosen two-sets. A three-set cannot contain two disjoint two-sets, so there is no double count. Relative to the proposed optimum this loses at least \(1+b(h-3)\). With no two-sets it can choose at most one extra low label. This proves the claimed complete classification, including h=3.

## Sufficiency from a missing-triple hypergraph

Read all singletons and pairs and the triples outside a maximum \(K_4^-\)-free 3-graph \(H\). For nested labels \(C\subset C\cup\{x\}\) with \(|C|=3\), the singleton \(x\) and three pairs from \(x\) into \(C\) supply exactly four differences. At least one of the triples consisting of \(x\) and two elements of \(C\) is queried, because all three omitted would form the broken tetrahedron. If \(|C|\ge4\), singles and pairs already give at least five differences in this case.

All other distances for two labels of size≥3 are handled by singles and pairs alone. Let \(d=|C\triangle D|\). If \(d\ge5\), use singles. For d=2,3 one has \(|C\cap D|\ge2\), and for d=4 at least one common mark. Each differing mark yields one singleton difference plus one pair difference per common mark; these give at least five. Empty versus a size≥3 label differs on at least three singles and three pairs. A singleton versus a size≥3 label either differs on at least four singles and three pairs, or, when contained, on at least two singles and three pairs. Thus the upper bound is \(h+\binom h2+\binom h3-\operatorname{ex}(h,K_4^-)\).

## Necessity, even with arbitrary high-degree reads

Given any successful query bank, make the omitted triples the edge set of \(H\). If a four-set supports a copy of \(K_4^-\), take a vertex \(x\) common to the three omitted triples and compare labels \(C\) and \(C\cup\{x\}\), where \(C\) is the remaining triple. The only possible differing reads are subsets of that four-set containing \(x\). With the three marked triples missing, at most four can be queried below degree four. So the four-set itself **must be queried**. No query of larger size can help that pair.

An optimal bank has \(O(h^3)\) reads from the upper construction. Hence the omitted hypergraph has only \(O(h^3)\) broken tetrahedra (up to four per forced four-set), not order \(h^4\). The [3-uniform hypergraph removal lemma](https://www.math.uni-hamburg.de/home/schacht/2009/gen_removal.pdf) deletes \(o(h^3)\) triples to make it \(K_4^-\)-free. Thus the number of omitted triples is at most \(\operatorname{ex}(h,K_4^-)+o(h^3)\), giving the matching lower coefficient. Substituting \(\pi(K_4^-)=2/7\) gives \(5/7\).

The named tetrahedron is not an analogy: the three faces through one vertex are exactly the three replacement queries for one missing distance unit. The fourth-degree read can mend one local violation, but the removal lemma prevents a macroscopic savings from doing so.


## A third wrong report forces every triple exactly

At three adversarial wrong reports the minimum distance is seven. The same maximum cardinality is now attained **only** by the empty label and all labels of size≥3. Indeed at most one label of size≤2 is allowed (the distance between any two is at most six), and a singleton or two-set would lose at least one three-set containing it. All size≥3 labels are mutually compatible and compatible with empty.

Comparing empty with each three-set now forces all seven nonempty queries inside that set. No larger query differs, so every singleton, pair and triple is mandatory. These queries suffice: for a nested difference of size one the smallest other label of size≥3 gives exactly seven differing reads at sizes one through three. For symmetric difference d≥2 and overlap size c≥1, the differing reads with one differing element and zero, one, or two shared elements already give \(d(1+c+\binom c2)\); for d=2 or 3 we have c≥2, and for d=4,5 we have c≥1. If the labels are disjoint, each has at least three elements and supplies seven reads of its own. For d≥7 the singletons suffice. For d=6 and c≥1 there are at least twelve differences using pairs and singletons. Hence the exact fixed cost at three wrong reports is \(h+\binom h2+\binom h3\). The jump from the \(5/7\) density to all triples is therefore real even though the largest number of retained impulses stays the same.
