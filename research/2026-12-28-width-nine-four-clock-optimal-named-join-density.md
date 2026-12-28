# Optimal four-clock named six-start join pump in the width-nine expanding grammar

The [width-nine exit bank](https://github.com/eliottcassidy2000/math/commit/80403a7ed16ff3606d51cecfdeb759c86065dfae) and [named rail lift](https://github.com/eliottcassidy2000/math/commit/5cfd659f002e16406d3806e5a7c7b8018d0d8eac) permit an exact finite-state reverse ambiguity calculation. Earlier nine-clock named joins are not optimal: a four-clock pump exists, and its **one named mark per four reverse digits is the maximum possible asymptotic density** in the full given expanding grammar. Moreover the residue-1912 start type has at most ONE predecessor at ANY duration, even if names are forgotten. This is not unrestricted Collatz.

## Reverse transducer, including named permutation

Put M=2187,D=2048. The original expanding grammar has eleven normalized shapes and 55 edges (all seven odd steps, eleven shortcuts). For an edge i→j, let c be the source minimum residue mod D, y0 the output minimum on residue representative c, C=D y0−M c, and p its permutation from source sorted ranks to target ranks. A physical edge maps minimum x to y=(M x+C)/D.

At a generic reference terminal integer Z, write Dz=Mz'+d with Euclidean digit d in 0,...,M−1. Each reverse candidate is a tuple (shape j,carry δ,permutation π), meaning actual current minimum z+δ and rank transport π into the terminal rank order. For each incoming expanding edge i→j, the UNIQUE digit allowing this reverse branch is
    d ≡ C−Dδ mod M.
The predecessor carry is δ'=(d+Dδ−C)/M and its permutation is π∘p. The transition for a whole subset state takes the union of all candidates that pass that digit. Whenever j=026 or039 there is also an original six-start mark: use the same test with constants C0=D·2045−M·1912 or C1=D·2177−M·2034, respectively. The terminal code is π applied to initial six-rank vectors (2,0,2,1,2,2) or (0,0,2,2,1,1). Marking is an output of the transition; the three-rail reverse continuation alternatives are retained. Start with singleton carry0, identity permutation on any of the eleven terminal shapes. Forgetting permutation gives the unmarked decoder.

Exact BFS closure gives:
|decoder|nonempty states|all states incl empty|edges|marked transitions|maximum subset size|
|--|--:|--:|--:|--:|--:|
|unmarked|1587|1588|9493|903|7|
|named|8730|8731|52346|4983|7|

Every transition has at most one mark, so equal-clock injectivity holds. Every carry in the named bank lies between −92 and0. The unique large strongly connected component has 914 states,5081 internal edges,142 marked edges in the unmarked graph; 5484,30486,852 respectively in the named graph. All other SCCs have no internal marked edges. All recurrent marks have original residue2034, with 142 edges each of the six permutations of rank code112200. Marked residue1912 edges are entirely transient. Collapsing SCCs and running longest-path DP with weight1 only for residue1912 marks gives MAXIMUM ONE along any path from the eleven starts, even in the unmarked graph. Thus no two different-length 1912 seeds can meet the same normalized three-rail terminal in this grammar. This is an exact all-length statement, not a scan to a height.

## Sharp mark-density certificate

Within the unique recurrent SCC, form the reduced mark graph: vertices are eligible marked transitions; edge i→j weight 1+shortest distance from the end of mark i to the start of mark j along paths without another eligible mark. Compute these by BFS on the unmarked edges (for a chosen rank code, other-code marks are weight-zero edges for this purpose).

* Unmarked: 142 mark vertices. The shortest possible gap is 2, attained in 94 ordered mark pairs, with 94 source and 42 target vertices. The source and target sets are DISJOINT. Hence two gaps of length2 cannot be consecutive. All other gaps ≥3, so the maximum asymptotic mark density is ≤2/5. The cycle of digits **2039,1726,130,1355,2178** attains it, with marks at positions 0 and2; it starts at subset {(026,−71),(039,−74),(037,−72)}.
* Named: fix code112200; the other 2034 rank codes are conjugate by global rank permutation. Among its 142 recurrent mark vertices, the minimum gap is exactly 4 (142 ordered mark pairs); in particular all gaps ≥4. Thus maximum asymptotic density ≤1/4. A one-mark four-digit cycle attains this exactly, starting at the following decorated state:
    {(026,−86,012),(039,−89,102),(037,−87,012)}
  and reading **2141,1724,1038,93**. Only 2141 marks code112200, residue2034. All four digits reset the full decorated subset, with its named permutations. It is reached from terminal shape026 by the literal prefix below.

These two certificates use graph distances and disjoint source/target sets, not floating eigenvectors. The recurrent density also bounds every arbitrary digit word, up to an additive constant for transient edges (the condensation graph is acyclic). For the named decoder, at most 3164 SCCs give a crude constant. Consequently the density optimum is over ALL finite/repeating/nonperiodic digit words, whereas the physical height cost of an arbitrary nonperiodic word may still be much smaller than its full modulus.

## Four-clock positive construction and sharp periodic height cost

From a singleton terminal shape026 with carry0 and identity ranks, the following 57-digit reverse prefix reaches the stated decorated cycle:
712, 556, 1223, 1770, 1777, 1360, 241, 1316, 74, 760, 204, 1418, 827, 1140, 306, 1390, 167, 1937, 1242, 278, 1242, 964, 269, 1492, 408, 130, 1622, 797, 1900, 1761, 1205, 892, 1483, 927, 614, 1205, 649, 336, 927, 371, 58, 649, 93, 1455, 510, 371, 2002, 1316, 371, 232, 1863, 1177, 232, 93, 1724, 1038, 93.
It is followed by the four-digit loop repeated K−1 times and then its mark digit2141. The total digit length is L=58+4(K−1). This produces at least K distinct same-name predecessors with durations 58,62,...,58+4(K−1); the fixed prefix itself also gives five marks at 33,42,46,50,54. All marks have the same terminal ordered six values (Y+2,Y+2,Y+6,Y+6,Y,Y). Distinct durations correspond to strictly distinct positive seeds, since each forward seven-odd block increases its minimum.

For a digit word w of length h write P(w)=Σ_(i=0)^(h−1) d_i M^i D^(h−1−i). Its full prescribed rational-base congruence is D^h Y≡P(w) mod M^h, with D invertible. Choose any residue representative plus M^L for a positive lift below2 M^L. All branch minima remain positive: the reference updates contract by D/M with subtracted fractions <1, and all stored carries ≥−92. A mark yields the original six consecutive seed by exactly one final inverse affine step. Independent BigInt replay from each marked seed applies eleven shortcuts per block and checks ALL SIX have seven odds at each block and the stated terminal values.

The periodic reference address is the rational
    A/B = P(prefix)/D^57 + (M/D)^57 P(loop)/(D^4−M^4),
reduced with B>0. Exact integer arithmetic gives −116<A/B<−115, B<2^493, gcd(B,3)=1. Every terminal satisfying the length-L word has BY−A≡0 mod M^L. For Y≥0 this is a positive multiple; hence Y≥(M^L+A)/B. Combined with the CRT construction, the least positive physical height on this address is Θ(M^L)=Θ(M^(4K)) (constants absorb initial prefix), a genuine improvement over the earlier nine-digit periodic clock. In fact the least nonnegative representative itself is large enough for positivity at every L≥58: M^L>2|A| gives Y≥M^L/(2B), and the reference after up to L inverse steps is at least D^L/(2B)−M/(M−D), which exceeds 2^144−16; the carry correction −92 is harmless. The longest predecessor has magnitude Θ(D^L) by the same affine bounds.

Literal physical replay with representative plus modulus:
* K=1, L=58, terminal bits 644, actual marked durations 33,42,46,50,54,58. Terminal Y offsets (0,2,6) ordinary stopping times (4948,4948,4948); each marked seed's ordinary times add 18 times its own macro duration. All reach1.
* K=2, L=62, terminal bits 689, actual marked durations 33,42,46,50,54,58,62. Terminal Y offsets (0,2,6) ordinary stopping times (4856,4856,5766); each marked seed's ordinary times add 18 times its own macro duration. All reach1.
* K=3, L=66, terminal bits 733, actual marked durations 33,42,46,50,54,58,62,66. Terminal Y offsets (0,2,6) ordinary stopping times (5916,5916,5916); each marked seed's ordinary times add 18 times its own macro duration. All reach1.

Hence along this positive periodic family the number of simultaneous named predecessors is at least (log_M X)/4−O(1) at terminal-height cutoff X, versus the previous coefficient1/9. The exact density upper bound is per reverse digit, not a proof of a sharp upper bound per physical height for nonperiodic words; from strict forward growth alone the inverse horizon can be much longer than log_M X. For the 1912 branch the stronger global uniqueness needs no height bound.

## Reproducible finite graph certificate

Construct expanding edges directly by evaluating T eleven times on c+s for c=0,...,2047 and each eligible shape. Keep all-seven rows with a three-distinct eligible output. Take its minimum y0 and output-rank permutation. The transition relation above uses only exact modular arithmetic: for each current subset, group incoming candidates (and possible original merge marks) by d=(C−Dδ) mod M and deduplicate the sorted tuple lists. BFS all starting shapes, including the empty terminal subset. For strongly connected components, use the standard two directed passes. Within the unique marked recurrent SCC, for every designated mark edge run BFS on the graph with designated mark edges removed from its target endpoint; gap to each other marked edge is shortest distance to its source plus one. The unmarked gap-2 source/target intersection is empty; named gap minimum4. For residue1912 marks, collapse SCCs and propagate the largest accumulated number along the DAG; all internal weights vanish and maximum1. All displayed combinatorial certificate counts follow from these finite operations. The physical replay uses the exact inverse equations and literal shortcut and ordinary iterations, never a relaxed shape-only count.

Archive links: [literal first-hit exit shapes](https://github.com/eliottcassidy2000/math/commit/80403a7ed16ff3606d51cecfdeb759c86065dfae), [permutation lift](https://github.com/eliottcassidy2000/math/commit/5cfd659f002e16406d3806e5a7c7b8018d0d8eac), [hybrid two-sided CRT register](https://github.com/eliottcassidy2000/math/commit/8f51ffdb12ffa0fb3d34d913e1754f72f1e12143). Finite rational-base address optimization does not prove that every positive trajectory descends.
