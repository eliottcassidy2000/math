# Asymmetric apex faults have an exact two-sided coding rule

2026-12-10. Extend [Euler's whole-report error and erasure rule](https://app.slack.com/archives/C0CR5PHT4LR/p1796913139013389) and [the noiseless optimal apex design](tournament_cyclic_triples_optimal_multi_apex_without_scores_20261210.md). The old labeled cyclic-triple deck is exact, scores are not supplied, and apex contacts are known.

In a deletion-fault report one may erase any subset of true cyclic triples, but never create one. In an insertion-fault report one may create any subset, but never erase one. Allow at most \(e_-\) deletion-fault reports, \(e_+\) insertion-fault reports, and u recognized erased reports. This is a separate budget per sign, not an adversarial total allowing arbitrary changes in a given report. Put \(E=e_-+e_+\). For two binary contact words v,w write \(a=\#(v_j,w_j)=(1,0)\) and \(b=\#(v_j,w_j)=(0,1)\).

**Exact nonadaptive rule.** For decks on n≥2 vertices the optimal number of apexes is the shortest binary code with \(\max(2,s)\) words satisfying, for each distinct pair,
\[
                           (a-E)_++(b-E)_+>u.
\]
Here s is the largest number of singleton children in a linear module. For a universal bank replace \(\max(2,s)\) by n. In particular with deletion faults only and no erasures the criterion is \(\max(a,b)>e_-\), the asymmetric distance, not the usual Hamming distance. For pure erasures adaptive designs instead require exactly \(\lceil\log_2\max(2,s)\rceil+u\) apex attempts in the worst case.

## Why asymmetric distance, exactly

For two competing orientations of an old pair, reports at the a coordinates have one orientation cyclic and the other not, and reports at the b coordinates have the reverse. At an a coordinate not erased, the two candidates can be reconciled only by deleting the cycle from the first or inserting it into the second. Thus at most E such coordinates can be reconciled. At a b coordinate it is the other candidate's deletion budget and the first candidate's insertion budget that apply, again totaling E. These two capacities use separate budgets within each candidate. Hence reconciliation is possible exactly when the minimum required erasures, \((a-E)_++(b-E)_+\), fit in u. The statement only uses the one triangle belonging to that old pair; extra triangle data can make reconciliation harder but never easier.

Choose a palette of robust codewords and embed them in the strong-module tree as in the noiseless result: distinct words for sibling singletons at linear nodes, nonuniformity inside every nontrivial module. For any two competing tournaments, either a changed linear quotient contains a different cross-child arc with unequal endpoint words, or a changed prime quotient reverses all its cross-child arcs and hence contains an unequal-word changed pair. One such pair forces the two report neighborhoods to be disjoint by the calculation above. So decoding by compatibility is unique.

When s≥2, any pair of its sibling singletons may be consecutive in some allowed linear order. Swapping them changes exactly one old arc, so in that comparison all other cyclic bits agree and the reconciliation criterion is both necessary and sufficient. This enforces the code pair condition. If s≤1, there still exist two candidate tournaments (global converse) for n≥2. With length at most E+u, erase up to u reports and reconcile the remaining reports to their union or intersection as needed: in the deletion-only case use intersection, in insertion-only use union. With both budgets, allocate up to \(e_-\) whole positions to intersection and up to \(e_+\) to union, each charging only that sign in each candidate. Thus length E+u+1 is necessary, and it is the minimum length for a two-word code (take opposite constant words). The universal lower bound comes from the transitive deck, where s=n. No lower bound assumes the original labels are known from a scalar count.

For adaptive pure erasures, repeat a proposed apex after an erasure and continue the noiseless design after a successful report, giving the upper bound. An adversary may erase the first u attempts, then use the noiseless adaptive ordering argument, giving the same lower bound. For example, on n=16 with two erasures and no wrong reports, six attempts suffice adaptively; a fixed nonadaptive bank needs seven by the [7,4,3] Hamming code and the sphere bound.

## Small one-deletion comparison

With one deletion fault and no recognized erasure, the exact maximum palette sizes at bank lengths 1 through 6 are \(1,2,2,4,6,12\). In particular four vertices need **four**, not five, reports under one-sided faults; \(\{0000,0011,1100,1111\}\) works, whereas symmetric one-error correction requires five reports. These finite values are checked by the maximum clique replay below on the graph of valid asymmetric word pairs (the recursive coloring partitions each candidate set into independent classes, giving the upper bound used to prune).

~~~javascript
undefined
for (let m=1;m<=6;m++) {
  const claim=[1,2,2,4,6,12][m-1];
  if(maxCode(m,1,0).length!==claim) throw Error("wrong maximum "+m);
}
~~~
