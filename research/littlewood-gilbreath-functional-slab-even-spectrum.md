# Complete cycle-even torsion spectrum at fixed slab rank

In [Gauss's functional crown slab law](https://github.com/eliottcassidy2000/math/blob/f66c981a8948288ba4b3d018e1e0fe088173f6b9/research/gauss-gilbreath-crown-functional-slab-smith-law.md), restrict to partial loopless maps with no odd cycle and E≥1 even cycles. Set t=m−2E, D=mK(K+1)/2−K², M=D−E (K odd, K≥3). The rank is mK−E and the torsion is cyclic. Its order runs over exactly:

- the large interval M−max(0,t−1),…,M;
- each d=1,…,t for which M mod d ≤ max(0,t−d−1).

These branches come respectively from all basins balanced and at least one basin unbalanced. In particular every d≤floor(t/2) occurs. Above half the spare-color budget the small values can have genuine gaps. At m=12,K=9,E=3 the spectrum is 1,2,3,4,6 and 451,…,456: 5 is missing, although 6 occurs. Gauss's m=4,K=9,E=1 spectrum is 1,2,97,98.

## Proof

Orient each even basin so its larger side is positive. Write its size as 2+α_i+2b_i, where its imbalance α_i≥0 and its smaller side has 1+b_i vertices. Gauss's terminal row has gcd of the α_i and M−j, with j=Σb_i+L, L the number of odd-depth vertices in sink components. Let s count all vertices in sink components. The budget is Σα_i+2Σb_i+s=t; and L≤max(0,s−1).

If the basins are balanced, j≤max(0,t−1). Each such j is attained by E bare transpositions and an independent unedited sink with j inward leaves, including j=0 with no sink needed when t=0.

Otherwise let the torsion order be d. Then d divides every α_i, so Σα_i≥d and j≤max(0,t−d−1) from the same budget. Since d also divides M−j, the least nonnegative residue M mod d has the required bound. Conversely, attach exactly d leaves to one vertex of one transposition, obtaining imbalance d with no change to its smaller side. If j=M mod d is positive, use j+1 of the t−d remaining colors for one unedited sink with j leaves. When j=0 no sink construction is necessary. All other spare colors remain unedited. The terminal row has gcd(d,M−j)=d. This proves exact sufficiency as well as necessity.

The two terms in the budget distinguish height spent on changing the bipartition from height spent on shifting its terminal mark. Enumerating all partial maps for m=3,…,6 and K=3,5,9 independently reproduced both ranges after rejecting maps with odd cycles. This is an integral finite tensor statement with no prime-tape realization claim.
