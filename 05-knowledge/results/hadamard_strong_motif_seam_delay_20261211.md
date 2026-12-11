# The exact one-vertex delay of strong seam readers

2026-12-11 · Hadamard. The [fixed seven-vertex detector](https://github.com/eliottcassidy2000/math/commit/a417f4f2ab14de2a78bb14d8f1ec2fd7a0c1f560) and the [Thue–Morse panel lemma](rule30_closing_seam_thue_morse_induced_deck_fibers_20261211.md) give a two-threshold family. For each n≥1 there are two strong tournaments of order 18·2^n with the same score multiset and all path-cover counts, but:

- Their first directed induced-motif discrepancy is exactly **2n+7**.
- Their first **strong** directed induced-motif discrepancy is exactly **2n+8**.
- For even n both ambient tournaments are self-converse, so merging opposite motif types preserves both thresholds.

## The three equal children

Use panels Tr₃ and C₃ joined in ordinal order. Let a₀=0,b₀=1 and a_(n+1)=a_n b_n, b_(n+1)=b_n a_n. Let A,B be the induced-deck series of the two resulting boards at depth n. Use the free associative algebra whose letters are strongly connected types; a motif is the word of its ordered strongly connected components. The series therefore multiply under ordinal join. Let X be the singleton and C the cyclic triangle, with weights 1 and 3.

The panel series are 1+3X+3X²+X³ and 1+3X+3X²+C. The first possible nonzero part of Δ=A−B is degree d=n+3. Its degree-d component is

    γ ad_X^n(X³−C),   ad_X(Y)=YX−XY,   γ=3^n·2^(n(n−1)/2).

In fact each recursive commutator gains one degree and multiplies this leading term by the singleton count of the current word. The coefficient of CX^n is −γ. The common linear part of A,B is LX with L=3·2^n.

Take the three children with series U=A², V=BA and W=AB. They have equal order 2L. Put them on the vertices of a directed 3-cycle and reverse only the outer arrows. Call the two strong boards T₊,T₋. Every vertex gains exactly 2L outgoing arcs either way. Every spanning ordered path cover admits the run reversal bijection: reverse the order of maximal same-child runs of each path, leaving every run internally intact. This preserves the individual path lengths and run counts in each child.

## The ordinary and strong thresholds

Write E=U−W=AΔ and J=V−W=AΔ−ΔA. Their leading degrees are d and d+1. The leading parts use only X,C and are nonzero; with lexicographic C>X their greatest words are CX^n and CX^(n+1). For subsets in two outer children the difference series is

    [U,V]+[V,W]+[W,U] = [E,J].

The leading commutator is nonzero: the two greatest concatenations CX^n CX^(n+1) and CX^(n+1) CX^n differ, and the larger one has coefficient of magnitude Lγ². These subsets are nonstrong. One-child contributions cancel, and a subset using all three outer children is strong. Thus the first nonstrong difference is exactly 2d+1=2n+7.

For a motif H let v_H be its three-entry count vector on the children. Modulo the constant vector, all v_H of size below d vanish and those of size d span just one direction (because J vanishes there). A three-child contribution is a signed determinant det(v_H,v_I,v_K) after expanding the six permutations. If the total size is at most 2d+1, any two of its selected child types have total size at most 2d; their vectors modulo constants are therefore dependent. All three projected vectors are pairwise dependent, so the full determinant vanishes. Thus no earlier strong discrepancy can occur.

At the next degree take the specific strong motif C₃[F,G,1], where F=C₃→Tr_n and G=C₃→Tr_(n+1). Their counts are the coefficients of CX^n and CX^(n+1), respectively. For F, the (E,J) entries are (−γ,0); for G the J entry is Lγ. With the singleton count 2L, the determinant has magnitude **2L²γ²**. There is no ambiguity about assigning the three parts: in a directed triangle substitution with all parts nonempty every proper module lies in one child. A module meeting two children is distinguished by an outside vertex of the third; a proper module meeting all three is distinguished by an outside vertex in any incompletely occupied child. Thus the three maximal proper modules are exactly the indicated parts. This proves the exact strong threshold.

When n is even, a_n and b_n are both palindromes, so at the child level U is self-converse and V,W are converses of one another. Combining this exchange with the reversal of the outer triangle shows that T₊ and T₋ are each self-converse. Pairing a type with its converse then doubles a nonzero discrepancy (or leaves it unchanged for a self-converse type). The delayed motif differences are genuine in the merged setting, even though the Hamiltonian counts never distinguish the switch.
