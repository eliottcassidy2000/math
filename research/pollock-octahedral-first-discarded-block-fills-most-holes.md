# The first discarded translate fills most of every large octahedral ladder hole

Continue the [exact gap ladder](https://github.com/eliottcassidy2000/math/blob/95bf660990169bdefa9a4fcc26ef65fdef168210/research/pollock-octahedral-spare-slot-ladder-exact-gaps.md). The largest joined interval cannot itself overlap the next rung forever. But there is no reason to discard every isolated translate. Keeping just the first isolated translate at each stage improves the missing-integer bound from order X^(2/3) to O(X^(4/9)), at the same slot and index orders.

Write O(n)=(2n³+n)/3, q(n)=O(n+1)-O(n), and I_j=[C_j,B_j] with length L_j and index cap H_j. The maximal-block rule gives B_j=B_(j−1)+O(H_j), and q(H_j−1)≤L_(j−1)<q(H_j). The next main interval starts at C_(j+1)=B_j+G_j+1 with G_j−q(H_j)=G_(j−1).

Retain the one extra interval
     
    J_j = I_(j−1)+O(H_j+1)
        = [B_j+δ_j+1, B_j+q(H_j)],   δ_j=q(H_j)−L_(j−1).

It was the first isolated translate omitted when constructing I_j. Since H_j+1>H_(j−1), its new index cannot duplicate any old one, and it uses precisely as many slots as I_j. For all sufficiently large j the residual j-th hole consists of just two pieces: δ_j integers on the left and G_(j−1) on the right. Here 1≤δ_j≤q(H_j)−q(H_j−1)=4H_j while G_(j−1)=O(H_(j−1)²)=O(H_j^(4/3)), using H_j∼H_(j−1)^(3/2)/√3. Thus the entire trimmed hole is O(H_j^(4/3)) near X of order H_j³. Previous holes sum to the same order by growth of the caps. The retained interval adds no slot beyond I_j and its total index stays O(H_j). There are still holes for this augmented rule: δ_j is always at least one and G_(j−1) eventually grows without bound. No prescribed-tail or seven-summand assertion follows.

For the 444-output illustrative seed, the first three original holes of lengths 45, 526 and 2771 become respectively: 45 if there is no predecessor block, then 37+45, then 35+526. The formulas are valid for a real octahedral bank with the seed's assumed certified cap and length, not a new assertion about what the abstract cap-zero seed represents.
