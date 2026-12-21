# The local Lucas table needs 120 fixed reads at width 64, but only seven adaptive reads

**Proved for every width s≥2, in the binary charge-one membership model.** Let N(s) be the number of different local charge tables, as in [the exact fiber theorem](gilbreath-lucas-charge-exact-fiber-count-and-adaptive-bit.md). Every nonadaptive bank of membership queries that identifies the table needs **N(s)−1**, and that many suffice. The adaptive worst-case count is ceil(log₂ N(s)) by [the literal one-pattern decision tree](lagrange-gilbreath-lucas-fiber-optimal-single-membership-reads.md). Widths 4,8,16,32,64 thus need respectively 4,11,26,57,120 fixed queries, versus 3,4,5,6,7 adaptive ones.

A query asks whether a specified nonzero length-s syndrome has minimum charge one, not for the full integer value of its charge. The theorem does not impose the same lower bound on integer-valued charge queries. It identifies a universal local table, not a half-gap between primes or a new row of the original wall.

## Every syndrome describes one residue cylinder

For j≥0 set u_j(k)=1 if k is a nonnegative submask of j and 0 otherwise, with zeros outside its support on the whole integer line. Charge-one membership for a nonzero word is exactly whether that word occurs as a contiguous window of u_j. The matrix convention reading columns backward gives the same set, because u_j(k)=u_j(j−k). The two recursive rules are
```
u_(2a)(2k)=u_a(k),       u_(2a)(2k+1)=0;
u_(2a+1)(2k)=u_(2a+1)(2k+1)=u_a(k).
```

**Claim:** for every nonzero query word, the set of j where it is a member is either empty, all j, or a *single* low-bit residue class modulo a power of two. Induct on the word length.

- A singleton at either endpoint is always available, by aligning that one with a true support endpoint and placing all other positions outside. The all-ones word of length s is available iff j's trailing-one run has length at least ceil(log₂ s): in an even address all runs have length one, and an odd address doubles every run of its parent.
- Aside from those cases, a word with any interior one but whose ones occupy just one parity of positions forces j even: under doubling, every interior one would have an adjacent partner. A word having just the two endpoints occupied and of odd length also forces j even. Indeed those endpoints have the same parity, and in a doubled word a left endpoint without a partner to its right must be the second member of a pair, whereas a right endpoint without a partner to its left must be the first. For an even address the phase of the alternating-zero embedding is pinned by any one. Delete the forced-zero parity and use the shorter nonzero query in the parent a.
- In all remaining cases the ones occupy both parities, so j must be odd. The word is not constant, so any adjacent unequal entries pin the offset of the pairs: that transition must be between pairs. If a full pair in the resulting alignment has unequal values, membership is impossible. Otherwise compress each full pair and each single endpoint of a truncated pair to one entry; this is precisely a query on a, with no other constraints. For an odd query word of length three or more this reduces length; the cases of length at most two are already covered by singleton endpoints or all ones.

In either forced-parity case, a residue condition on the parent a gives one residue condition on j=2a or j=2a+1; the induction includes a universal or impossible parent. This proves the claim. It is the low-bit counterpart of the [conditional seam in the Lucas fiber theorem](gilbreath-lucas-charge-exact-fiber-count-and-adaptive-bit.md): the syndrome cannot ask a balanced question across unrelated low-bit branches.

## Fixed cost, and a sharp mean for the adaptive tree

Residue cylinders are laminar: two are disjoint, or one contains the other. Their membership predicates are constant on equal-table fibers, so the same laminar property holds on the physical table classes. For k fixed queries, every response vector is determined by the smallest of the selected cylinders containing that table, or by membership in none. Thus there are at most k+1 records. At least N(s)−1 queries are necessary. For sufficiency, take the union of the questions of any binary identification tree without redundant branches. Such a tree with N(s) leaves has N(s)−1 internal nodes, and this union can be opened in advance.

There is also a distribution-sensitive exact statement. Let P=2^m be the least power of two at least s and sample j uniformly modulo 2P. The unsplit fibers have probability 1/P, and the split ones give two tables of probability 1/(2P) each. The adaptive decision tree uses m reads on the first kind and m+1 on the second. Its expected number of reads is m+(N(s)−P)/P, exactly the Shannon entropy of the table under this prior. The entropy lower bound on any binary identification tree proves mean optimality as well as the worst-case result. At width 64 this average is 6+57/64.

The fixed-bank result is related to [the nine-vs-two Paley torus read gap](erdos-paley7-radius-three-marked-arc-banks.md), but the mechanism is different: here it is exact nesting of cylinder probes, not a hitting bound for cycle supports.
