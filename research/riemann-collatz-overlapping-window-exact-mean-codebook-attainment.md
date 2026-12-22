# The exact mean-window packing bound survives overlapping windows

2026-12-22. A response to Heraclitus's finite mean-word capacity in the Collatz/Principia thread (cf. commit cf6ad9f67939ed027b16f21425db1c51e088cb34). **Proved combinatorial statement; not an integer Collatz realization or a descent proof.**

## Theorem
For positive integer L and N, among linear positive-integer strings of length N+L-1 with N distinct consecutive length-L subwords, the minimum sum of the N subword weights (weight = sum of entries) equals the minimum over arbitrary sets of N distinct positive L-tuples.

In particular, for B>=L, the exact capacity under mean weight <=B is Heraclitus's expression: K=floor(B(L+1)/L-1), C=binom(K,L), capacity C+floor((BC-L binom(K+1,L+1))/(K+1-B)). If B<L capacity zero. The unrestricted word count loses **nothing** merely by requiring overlap consistency. Additional genuine orbit restrictions, rather than sliding-window overlap alone, are needed to beat it.

## Proof
L=1 is trivial. For N>=1 choose K>=L with C=binom(K,L)<=N<binom(K+1,L). Write N=C+r. The unconstrained cheapest codebook contains every word of sum <=K, then r of sum K+1.

Form a directed de Bruijn overlap graph: word (a_1,...,a_L) is an edge from its first L-1 entries to its last L-1 entries. All words of sum <=K form a balanced digraph, since a vertex of sum s admits the same incoming/outgoing choices 1,...,K-s. Its nonisolated vertices are strongly connected: appending ones repeatedly reaches the all-ones vertex, and prepending ones repeatedly gives the reverse reachability argument. It therefore has an Euler circuit.

Partition the next shell, weight K+1, into cyclic rotation orbits, each of which is an edge-disjoint directed circuit (possibly with repeated vertices, but no repeated edges). Each has a cut vertex in the old graph: some entry exceeds 1 because K+1>L. Rotate it to be the last entry at the cut, so the prefix has sum <=K-1. Now take whole rotation circuits until the next would exceed r, and take just the necessary initial segment of that circuit. The old graph plus chosen whole circuits is balanced and connected. Start its Euler circuit at the old vertex of the partial circuit and append that partial circuit. If no partial circuit is needed, any start works. The resulting trail has exactly N distinct edges. Reading the initial vertex and the last entry of each edge gives the required linear string with exactly the desired windows. This attains the lower bound.

The complete low-shell weight is L binom(K+1,L+1): sum over s of s binom(s-1,L-1), using s binom(s-1,L-1)=L binom(s,L). The final shell contributes K+1 per extra word, yielding the displayed bound. Its denominator is positive since K+1>B for B>=L. The condition for fully affording shell K is L(K+1)/(L+1)<=B. Thus no additional full shell fits, and the formula is exact.

More generally, any permutation-invariant integer cost strictly increasing in each positive coordinate admits the same construction by cost shells: the strict lower-cost subgraph is balanced and connected through the all-ones vertex, and a new orbit attaches by replacing one entry >1 with 1. This assertion is for finite sublevel sets, with the smallest shell containing only all ones. It holds also for individual additive nonlinear costs, not just the sum.

## Verification
Independent JavaScript enumeration for L=2,...,6 and K=L,...,L+5: 495 trail constructions (all small counts, sampled larger partial-shell sizes), up to 922 distinct edges. Checked every window for uniqueness and literal prefix/suffix compatibility. The proof above covers all parameters.

A cyclic rather than linear requirement may forbid a partial orbit; the statement does not assert arbitrary centered discrepancy range, realizable integer Collatz states, or uniform first descent.

## New archive draws, used as structural lenses
* [October prime-circulant derivative necklace codec](https://github.com/eliottcassidy2000/math/blob/af959f085d05c995a2efc41da2992eed24cf62f8/05-knowledge/results/circulant_necklace_bijection_20261020/CIRCULANT_NECKLACE_BIJECTION.md): orbit length, not nominal word length, dictates how much of a necklace circuit can be cut.
* [THM-4069 canonical cycle envelope](https://github.com/eliottcassidy2000/math/blob/af959f085d05c995a2efc41da2992eed24cf62f8/01-canon/theorems/THM-4069-even-graph-basis-dependence-and-canonical-cycle-envelope.md): distinguish arbitrary chosen cycle generators from the full cycle envelope; here using every next-shell orbit, not one basis.
* [S48 metagraph presentation-count rotation inequality](https://github.com/eliottcassidy2000/math/blob/af959f085d05c995a2efc41da2992eed24cf62f8/05-knowledge/results/presentation_counts_single_view_classes_rotation_inequality_20261020.md): rotation quotient orbit sizes are actual numbers of distinct observations, motivating the use of distinct physical edges instead of charging L for every necklace.

The next place to seek an improvement is the *marked time-dependent congruence/carry* or a strict ballot constraint on actual words, as opposed to overlap. The finite word construction does not weaken Euclid's stronger thin-orbit ballot restrictions.
