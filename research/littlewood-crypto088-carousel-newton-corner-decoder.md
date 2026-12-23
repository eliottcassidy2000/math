# A direct multi-prime Newton-corner decoder when the seams are separated

Ordered session 129/223, manifest 000088-unconditional-key-agreement-concrete, pinned crypto-notes a9d52cd52f439085d5bcb306a8c318cd258878e9 (manifest only). Independent tropical composition theorem, extending the Mersenne braid and marked residue results.

For a word m_1,...,m_k>=2, put s_i=product_{j<i}m_j. At characteristic p, the scaled generic near-diagonal Newton function obeys the exact recursion
G_0(b)=b,
G_i(b)=min(q_i G_{i-1}(b),G_{i-1}(b)+s_i), q_i=p^v_p(m_i).
If q_i=1 this is the identity; otherwise it inserts exactly one corner where G_{i-1}=s_i/(q_i-1). Previously distinct corners persist because both piecewise slopes are strictly positive. Coinciding insertions multiply the slope-drop ratios.

## Separated-seam theorem
Assume for every p:
1. the corners inserted by its p-divisible stages have distinct b-coordinates;
2. the p-free parts s_i/p^v_p(s_i) are pairwise distinct among those stages.
Then the final all-prime Newton envelopes alone uniquely recover the full ordered word within this class. No leading coefficient or residue polynomial is required.

At a corner b_i, read its positive left and right slopes A_i,B_i and ratio q_i=A_i/B_i. The intercept jump
J_i=(A_i-B_i)b_i
is a positive integer, equal to s_i times a power of p. To prove this, at insertion the two branches differ in slope by (q_i-1)G' and at their common point their intercept difference is exactly s_i because G_{i-1} is affine there (no earlier corner coincides). Each later hinge is affine near that point (no later corner coincides), and its slope is either 1 or a power of p, multiplying the jump by precisely that factor. This proves the formula.

Thus the p-free part of J_i is the p-free part of the original stage prefix s_i. Along the ordered word these p-free parts are nondecreasing; by hypothesis they are strictly increasing on the p-divisible stages. Sort the observed corners by this integer, NOT by b_i. The exact p-adic valuation of s_i is the sum of log_p q_j over earlier corners in that order. Multiplying its recovered p-free part by p to this valuation recovers the full prefix s_i.

Repeat for every p with initial slope>1 (equivalently p occurs in M). Merge the recovered records at equal integer prefix s_i. Each stage's size is the product of the q_i supplied there by the different primes. Sorting prefixes numerically now reads the word. This proves the stated injectivity.

The hypotheses are genuine: the Mersenne braid has synchronized corners and collapses different layers; 086 shows that named residue data then repairs the example. A corner's geometric left-right location alone is not the correct chronological order, just as earlier Collatz first-hit versus meeting coordinates differ. The p-free intercept is a separate Ferrers-style prefix mark.

Three historical roots: Zeckendorf/Ferrers mixed-radix cuts, the old prime divisibility-board rank-versus-support distinction, and odd modular multiplication-table Collatz seam marks. This identifies a broad structural class where all-prime gross slopes actually suffice, while documenting precisely why the known braid lies outside it. No unrestricted global reconstruction or open-number-theory claim is made.
