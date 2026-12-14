# At sufficient depth an interior odd-prime defect makes the apex fully variable

Use [Weil's arbitrary-sign realization and unit-square marker classification](https://github.com/eliottcassidy2000/math/blob/c37dde5fc03ca5d1bc0a78bd39700a23f660dc4b/research/weil_gilbreath_odd_moduli_universal_square_colors_and_edge_markers_20261214.md) and the [growing-depth prime edge panels](https://github.com/eliottcassidy2000/math/blob/1d5492655c22dcc9ca3bd39cae3d20816204a978/research/gilbreath_growing_depth_sign_independent_prime_panels_20261214.md). Here the question is not whether a square color is fixed, but whether the residue data alone can ever certify that the final cell is nonzero.

**Theorem.** Fix an odd prime p. Let x_0,...,x_r be top residues in F_p, with first increments d_i=x_(i+1)−x_i. If r≥4p(p−1)+2(p−2)+1, then:
- If some interior increment d_j with 0<j<r−1 is nonzero, the apex takes **all p residues** over the positive integer lifts of the same top word.
- Otherwise its exact residue set is {±d_0±d_(r−1)}, independently choosing the two signs (zero values just remove a sign distinction). Thus in this case the residue word certifies nondivisibility exactly when d_0 is neither d_(r−1) nor its negative. For p=3 the two alternatives already hold for all r≥2.

This gives an upper limit on sign-free *certificates*. It is not a uniform upper bound on runs of divisible cells on the actual prime tape. Arbitrary positive lifts are not claimed to be consecutive-prime half-gaps.

## 1. Middle support immediately gives surjectivity

As in Weil's proof, every choice of strict fold signs is attained at every top residue word: choose rows backward with large shifts, then dilate a strict integer chamber by a large multiple of p and add residue representatives. In symbolic rows let the current raw increment vector be a. Give each entry a sign before the next adjacent subtraction. The next raw support can be made exactly the Boolean OR of neighboring old supports: when both are nonzero choose the next sign to avoid their equality, and move left to right. This uses only p odd. Therefore any nonzero d_j with p−2≤j≤r−(p−1) can make all entries nonzero at width p−1.

For any width there exists a fixed lower linear read with every coefficient a unit mod p: expand the apex backward, choosing neighboring coefficient signs to avoid a zero difference, as in Weil's all-unit read. At width p−1, vary the independent signs immediately above that read. Signed sums of p−1 nonzero field elements fill F_p: each step adjoining choices ±c gives at least one more element until all p are reached, because a proper subset cannot be invariant under translation by 2c. This proves surjectivity in the middle-support case.

For p=3, the cut has width two, and every interior index belongs to the middle range. That proves the first clause at all r≥2 without the next construction.

## 2. Control near the edge with signed triangular maps

If the middle is zero, support lies in the first and last l=p−2 positions. These stay separate under all comparisons until the remaining width is at most 2l; each raw support advances by the same Boolean envelope. Suppose an interior nonzero is in the left edge segment, the right case following by reflection.

On the l left coordinates, while the following position is zero, each step has form T D where T=I−S is the unipotent upper shift difference and D is a diagonal ±1 matrix. Interpret Sx at i as x_(i+1), with x_l=0. The overall sign choice in the actual signed differences can implement T D because ordinary signed subtraction is its negative when all signs are reversed. Here T^p=I since l<p. Let D_0 flip just coordinate zero. The following signed word is implementable in exactly 3p steps:
```
R = D_0 T D_0 T^(−1) = I + 2 E_(0,1) T^(−1).
```
Indeed T^(−1) uses p−1 steps with D=I, and D_0 is T^(p−1)(T D_0), costing p steps. The displayed matrix identity follows from D_0 T D_0=T+2E_(0,1).

For k=1,...,l−1, the conjugate T^(−k) R T^k uses 4p steps and adds 2(T^(k−1)a)_1 to coordinate zero without changing any other coordinate. The quantity it adds is nonzero for at least one k if an interior coordinate of this segment is nonzero: the coefficient matrix expressing (T^j a)_1 for j=0,...,l−2 in terms of a_1,...,a_(l−1) is triangular with diagonal signs, by the binomial formula. Fix such a k for the given word. By repeating the conjugate 0,...,p−1 times, then padding with identity words T^p, one can set coordinate zero to any field element in **exactly 4p(p−1)** steps, preserving all other left coordinates. Hold every sign on the right fixed during this process. Since the remaining width is still at least 2l+1, no choices propagate between the two edge segments within those steps. Now fix a lower all-unit read and any final signs not already included. The variation of coordinate zero gives every possible apex residue.

## 3. Only two edge defects are different

If all interior increments vanish, the two extreme defects travel along disjoint boundary chains. They meet only at the last two-input comparison. Their signs can be chosen independently, giving exactly the asserted four-or-fewer possibilities. This includes the single edge panel as a special case, and it allows two-endpoint certificates with distinct sign-orbits (possible for p≥5). Over an odd composite the same sign choices may couple its prime factors; surjectivity onto each factor separately does not establish simultaneous CRT surjectivity.

**Implication for the main problem.** A deep residue-only proof cannot rule out divisibility on an actual window with any interior nonzero increment. One must then use the ordering/height information of the actual prime lift, or a correlated argument across windows. Short prime panels certify nonzero cells precisely because they avoid that lost comparison information, but their counts cannot be promoted to full run bounds by treating all residues as rigid colors.
