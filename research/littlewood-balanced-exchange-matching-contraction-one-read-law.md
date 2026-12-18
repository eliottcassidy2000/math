# Which balanced verifier gaps need one read or two?

In the [balanced paired-exchange model](https://github.com/eliottcassidy2000/math/blob/d03d79cea32ecd6d3ee47a15ba5ecd3d75906aca/research/singleton-balanced-paired-quadratic-full-defect-onset.md), two extra reads always suffice. Here is an exact distinction between one and two, based on a matching contraction. The distinction is invisible to the exact-cost semigroup: a cycle C_(2m) and a complete bipartite bank K_(m,m) have the same exact levels, but different costs at most gaps.

Let the bipartite exchange graph have balanced components with m_i vertices per shore. A support is either a base shore or its swap across a named edge, with its complement also installed. Assume a perfect matching in each component and contract its pairs to vertices. Direct the edge A_i B_j from pair i to pair j and ignore loops. Suppose each contracted digraph is strongly connected and stays strongly connected after deleting any one vertex (a singleton or empty graph imposes no condition). This includes complete bipartite components and many sparser ones. Set S=⟨m_1,m_2,…⟩. Then the exact whole defect is

    B(k)−2k = 0   if k∈S,
               1   if k∉S but k+1∈S,
               2   otherwise.

In particular, beyond the conductor on the lattice of g=gcd(m_i), the deficit is zero at residue 0, one at residue −1 if distinct, and two at all other residues.

## A cost-2k+1 cover marks exactly one matched pair

By swapping the shore names if needed, the heavier shore A has total k+1; B has k. For every edge, the exchange and its complement are feasible exactly when its A endpoint minus its B endpoint is in {0,1}. On matched edges these nonnegative differences sum to one. Thus precisely one pair p has difference one. Write the B weight of pair i as t_i. Unmarked arcs i→j enforce 0≤t_i−t_j≤1; arcs out of p enforce 0≤t_j−t_p≤1.

In an entirely unmarked component, directed paths in both directions make all t_i equal. In the marked component, after deleting p, all remaining t_i equal a common t, and the arcs incident to p imply t−t_p∈{0,1}. For a singleton marked component no change of its t is needed. Consequently the light mass k is either already in S or is one less than a positive level in S: in the differing case, replacing t_p=t−1 by t adds one to the light mass. Conversely if k+1 has a positive representation in S, take its uniform-component exact cover and delete one read from a B endpoint in a positively weighted component. The paired comparisons now differ by zero or one, and the two total masses are k and k+1. If k is already in S it has its exact-cost cover. At other k the 2k+1 characterization and the universal 2k+2 bound give the result.

More generally the marked-pair switch replaces the order digraph by reversing all nonloop arcs out of p, with every resulting arc still constrained to have weight difference zero or one in its directed order. It tracks a particular defect witness without presuming that the contracted graph is robustly connected.

## Same periods, different holes

A single complete K_(m,m) with m≥3 has exact levels mℕ; among the gaps only residue m−1 has defect one. For a single alternating cycle C_(2m), m≥3, matching contraction is a directed m-cycle. Reversing one outgoing arc at its marked vertex makes an acyclic directed graph. Give t=1 on any initial segment of a topological ordering and zero elsewhere. Every prescribed arc drop is zero or one, and the light mass is the length of the segment. This supplies cost 2k+1 for every residue; adding uniform exact covers supplies it for every k. Thus every nonmultiple has defect one on the cycle.

For m=3, a six-probe cycle and K_(3,3) both have period three and identical exact-cost levels. At levels 1 mod 3 the cycle needs one extra read and the complete bank needs two. This is a repeatable-verifier comparison, not a fixed Rule 30 decoding claim.
