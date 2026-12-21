# The signed Petersen seven-period has exactly four finite exceptions

Close the preperiod in [Weil's six-name signed deficit law](https://github.com/eliottcassidy2000/math/blob/efce20de0fd2b01d1b59ea61c981853bbae18721/research/weil-petersen-fixed-distance-eight-period-without-search.md) using the [physical-bank table](https://github.com/eliottcassidy2000/math/blob/6ae5812a95905484c624a5f44f19916d3dc742eb/research/cauchy-petersen-slab-full-mixed-error-erasure-fixed-profile.md) as a check. This is fixed pair membership with unknown global calibration; above distance 21 it is the abstract model with unlimited copies, not a new physical Petersen edge.

For D=7q+r, 0≤r<7, put F(D)=15q+[0,3,6,7,10,13,14][r]. The exact minimum equals F(D) except at D=1,3,10,17, with excess +2,+2,+2,+1 respectively. In particular it holds at every D≥18, and the translation B(D+7)=B(D)+15 first holds on the full tail starting at D=18. There are four exceptional distances (the three +2 entries and one +1 entry).

## Why the small deficits fail

Write N for reads, d_ij for the distance before calibration reversal, and y_ij=N−D−d_ij. The signed bank requires 0≤y_ij≤N−2D. With Y=Σy_ij=7N−15D and y_i=Σ_j y_ij, the incidence multiplicities satisfy

    w_ij = N−2D−(y_i+y_j−2y_ij)/4.

Hence the row residues mod four must obey the shore rule in Weil's proof: for even Y, odd deficits form a cut; for odd Y they form the within-shore pairs. The integrality condition requires the y_i residues to agree with the corresponding shore labels (up to simultaneously swapping the labels).

At residue r=3 the lower-bound candidate N=15q+7 gives Y=4. A nontrivial cut on six names has at least five pairs, so all deficits are even. Two separate weight-two edges cannot work: their row residues are not constant mod four, as the constant shore bits would require. Thus the only possibility is one weight-four deficit. This already forces N−2D=q+1≥4. It is sufficient: its endpoint row deductions in the displayed formula are either zero or one; all other deductions are zero. Thus this residue attains the lower bound for the first time at q=3.

Adding one read to the candidate gives Y=11. The only possible odd support is the union of the complete graphs on shores of size 2 and 4: the other splits give an even number of odd deficits or require fifteen. Start with these seven unit entries. Their row sums are 1 and 3, and to keep the necessary residues one must flip either none of the six residues mod four or all six. The two remaining weight-two increments on distinct edges flip precisely two or four rows, so they must land on the same edge. Thus some deficit is at least four, forcing N−2D=q+2≥4. At q=2 put the double increment on one cross edge: the deficits are the seven unit indicators plus four at this edge. The row deductions in the formula are one or two, so the witness uses at most three physical copies. This gives the exceptional optimum 38 at D=17. At q=0,1 an extra two reads are necessary and sufficient (simple witnesses below).

For D=1, three reads cannot distinguish twelve signed states. Four reads cannot work either. In a feasible bank there is at most one isolate and no two-vertex component, since both endpoints would have identical incidence words. The only possible support shapes on four edges are a tree on five names plus an isolate, or two three-name paths. In either case some at-most-two nonadjacent names meet all four edges (take the small bipartition shore of the tree, or the centers of the paths). If it is one name, pair it with the isolate. These two incidence words are complements, forbidden. A five-edge star succeeds.

## Witnesses, lifting, and scope

In lexicographic order on the fifteen logical pairs, three short exception witnesses are

    D=1, N=5:   111110000000000
    D=3, N=9:   111111100010100
    D=10,N=24:  111111122212233.

At residues 2,4,5,6 the lower bound is attained already at q=0 by the physical-bank witnesses for D=2,4,5,6. At r=1 it is attained at q=1 by one full K₆ layer plus one triangle (D=8,N=18). At r=0 it is always attained by full layers. Adding one K₆ layer adds 15 reads, increases each unsigned distance by 8, and increases each cross-sign distance by 7, thereby lifting every equality witness. The lower bound comes from Weil's deficit constants, so no additional exceptions can occur.

The [unsigned eight-period](https://github.com/eliottcassidy2000/math/blob/efce20de0fd2b01d1b59ea61c981853bbae18721/research/weil-petersen-fixed-distance-eight-period-without-search.md) comes from the other distance wall. The [local many-name slab result](https://github.com/eliottcassidy2000/math/blob/0b8e03a836bd2f245d7e6d507cb87952bd5fe502/research/cauchy-slab-local-pair-even-distance-exact-remainder.md) gives a different exact calibration boundary, at the smallest admissible atlas. The [Gilbreath Pascal bank](https://github.com/eliottcassidy2000/math/blob/9dc4282355bae20321d38f4490eb52a6f85af36a/research/shannon-gilbreath-cap-three-one-wrong-physical-read.md) shares the distance test for wrong reports, but it has no K₆ layer and no reason to repeat on either period.
