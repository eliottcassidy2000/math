# Complement clock: exact covered degree optimum with one C-hole per row

The [odd-shore phase theorem](erdos600-1033-odd-shore-two-port-exact-phase-gluing.md) optimizes books and coverage, but does not generally balance both shores for #1033. The complement gives a direct balanced construction for t=c−1, c≥2, without a parity condition on b. Write
```
l=floor(2a/b), u=ceil(2a/b), p=floor(a/c), P=ceil(a/c).
L=l−ceil(2P/b), U=u−floor(2p/b).
```
There is a single fill with all BC page counts in [L,U], both shore degree lists balanced, and AB,AC page counts c−1,2. In particular if L≥1 it achieves the **exact** minimum maximum triangle degree sum among covered fills, namely b+c+2+t+u+(a−p). If also U≤max(c−1,2,ceil((c−1)u/c),ceil(2(a−p)/b)), it simultaneously attains the universal book lower bound. In general this is a sufficient test, not a new exact book theorem.

For the construction choose the omitted C-label on each row of A, assigning exactly p or P rows to each label. Process these groups consecutively on an uninterrupted two-step B-clock: give each row the next two distinct names, and advance by two (b≥2). Then n_i, the total B-degree into A, is l or u. The number o_ij of occurrences of B-label i among rows omitting C-label j is floor(2h_j/b) or ceil(2h_j/b), where h_j is p or P. Thus the actual BC book size equals n_i−o_ij, lies in [L,U], and the C-degree into A equals a−h_j. When L≥1 every B,C pair appears in a triangle, including those of maximal shore degrees. The degree formula follows by averaging to lower bound each shore maximum and observing that the clock realizes both lower bounds. Complementing here saves the phase gap: the one-hole ledger balances like a one-port allocation even though the original t may be large.

Example in the formerly nondivisible regime: a=19,b=5,c=5,t=4. Here l=7,u=8,p=3,P=4, L=5, U=7. The universal book lower bound is 7, and the covered triangle degree optimum is 40. The complement clock achieves both (as well as full coverage). The template does not settle the unrestricted Erdős problems.
