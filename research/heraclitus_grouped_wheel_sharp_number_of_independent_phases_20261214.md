# Sharp phase concurrency for equality partitions on a small wheel

[Grouped phase probes](https://github.com/eliottcassidy2000/math/blob/600049d374242985c3485fbd628addc5a8172ad4/research/gilbreath_wheel_partition_integral_probes_20261214.md) recover the complete partition histogram integrally if an independent phase can be assigned to every nonsingleton block of a requested partition. If only p residues exist, many of those blocks are unnecessary.

**Theorem.** For k named marks on a p-residue wheel, the exact number of independent shared groups required *per probe* to recover arbitrary integer-weighted equality partition histograms is
```
m = min(p−1, floor(k/2)).
```
A group requires at least two marks. The total number of probes may be much greater than m. This describes weight-independent linear measurements; the counterexample also defeats adaptive choice of probes with the same group cap.

## Integral upper bound using anchors

As in the grouped wheel note, expansion of each raw response is triangular with leading sign ±1 in the equality-incidence functions. Refining a probe by retaining only a subset of each block never creates more nonsingleton blocks. Consequently raw probes with at most r groups and products of at most r disjoint monochromatic-block indicators span the same integer lattice.

To read one exact class histogram entry, fix its target partition. If it has fewer than p classes, choose one anchor per class; if it has p classes, choose anchors in only p−1 of them. Require that the chosen anchors have pairwise distinct residues. Then require that each anchored class is *exactly* its specified set of marks: members must equal the anchor, nonmembers must not equal it. Once these requirements hold, any unanchored marks belong to the one remaining color and therefore form the last class. This uses the fact that their equality type is being measured on an actual p-residue wheel.

Expand the exclusions by inclusion–exclusion. Any term prescribing one mark to equal two different anchors vanishes on the anchor-distinct locus; discard it. The other equalities put disjoint sets around at most p−1 anchors. Finally expand anchor distinctness by inclusion–exclusion on anchor-pair equality: every term only *merges* some of the anchored groups and cannot increase their number. Thus each exact class indicator is an integer linear combination of incidence probes using at most p−1 groups. Also any partition naturally has at most floor(k/2) nonsingleton blocks, providing the other upper bound.

## Matching lower bound: one hidden color and a permutation trade

Use 2m named marks split into L_1,...,L_m and R_1,...,R_m; m+1 available colors suffice. Label the left marks by 1,...,m. For each permutation sigma of 1,...,m+1 assign R_j color sigma(j), and send that tuple to the even or odd bank according to the sign of sigma. Colors within each half are distinct. Equality can only pair one left mark with one right mark, revealing the first m images except that an unmatched right mark is in hidden color m+1. This still determines those m images and the entire permutation, including its unreported last position. The two banks have disjoint equality types.

A nonzero incidence probe with r groups imposes r disjoint left–right matches, hence at most r permutation assignments. If r<m, there are at least two free positions in the m+1 permutation. Swapping those positions pairs an even completion with an odd one. Thus the two banks have identical incidence and raw measurements for every probe with fewer than m groups, but distinct histograms. Additional marks, if any, can all duplicate the first mark: collapsing those duplicates in an incidence probe can only remove or merge groups, not increase the number. The case m=0 has only one equality type and needs only the total.

Examples: the binary wheel needs just one group for arbitrarily many marks; two groups suffice at ternary wheels for arbitrarily many marks and are necessary already at four. For large residue alphabets the floor(k/2) cap is tight. This conclusion is a theorem about admissibility/phase readouts, not a claim that actual consecutive-prime patterns realize all equality types.
