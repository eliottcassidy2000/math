# An odd-prime common-midpoint gate needs logarithmic packet size

This extends [Weil's mod-seven pairwise-versus-common midpoint example](https://github.com/eliottcassidy2000/math/blob/b520b79d1d29dce7e37105e7e508e4c3b37a4952/research/weil-gilbreath-deep-rough-pairwise-versus-common-midpoint.md). It is an exact finite-field obstruction, not a claim that the necessary packets of residues are realized by near-square rough survivors.

For an odd prime p let Q be the square residues including 0, and consider nonzero labels n. A collection of labels passes iff some s∈Q has s−n∈Q for every label. This is the shared midpoint-square test. For p=3 mod 4 use the Paley tournament arrow n→s when s−n is a nonzero square; include the equality option n=s and restrict the witness s to Q. Thus the rule is precisely a common **closed** out-neighbor in a marked set, not merely pairwise dominance. For p=1 mod 4 it is the corresponding Paley graph intersection.

Let b(p) be the fewest distinct labels making the test fail. For all sufficiently large p,

    (1/2) log₂ p − log₂ log₂ p − O(1) ≤ b(p)
    b(p) ≤ floor(log₂((p+1)/2)) + 1.

Lower bound: take m distinct nonzero labels, include 0 as an extra marked point, and require all m+1 translates s, s−n₁,…,s−nₘ to be nonzero squares. This is stronger than the gate. Expand 2^(−m−1) product(1+χ(s−n)) over the m+1 marks, χ the quadratic character. Its sum is at least p/2^(m+1)−(m+1)√p using the [classical Weil bound](https://pmc.ncbi.nlm.nih.gov/articles/PMC1079093/) on each nonempty product of distinct linear factors, which is squarefree and not a square. Correct for the at most m+1 zeros by subtracting m+1. The result is positive throughout the claimed range with a suitable constant.

Upper bound: any fixed s∈Q permits exactly |Q|−1=(p−1)/2 nonzero labels. For any live witness set U⊆Q, averaging over a uniform nonzero label leaves exactly |U|/2 witnesses. Some label retains at most floor(|U|/2). If U is nonempty, a previously imposed label retains all of U, so the greedy sequence can always use fresh labels. More than log₂|Q| steps empty the set. This is an argument about a minimum obstruction, not a claim that all inclusion-minimal obstructions are this small.

Direct bit-mask replay of inclusion-minimal failed packets, with exact cardinality:
 
    p      size 2    size 3    size 4
    3         1        0         0
    5         3        0         0
    7         3        4         0
    11        0       60         0
    13        0       92         0
    17        0      152        62
    19        0      156       243
    23        0      176      1023

No other cardinality in those eight boards. At 17, {1,2,3,8} passes every triple and fails jointly; deleting 1,2,3,8 in turn leaves witness-square sets {4}, {16}, {0}, {1/2}, respectively. The exhaustive check intersected the witness masks for every subset, then tested the subsets missing a single label for minimality.

Consequence: as the odd comparison prime grows one cannot replace the joint gate with any fixed-size packet test, even locally on one residue board. For the prime-adjacency application one still needs the original absolute band, its near-square sieve, and actual survivor realization. This gives no bound at the prime-2 wall.
