# A low-budget two-hub Moore repair cannot touch the reference branch

2026-12-10. Uses [the spectral repair ledger](slack_seminar_moore57_spectral_repair_155_replacements_20261210.md) and [Euler's exact 6/7 point transport table](https://app.slack.com/archives/C0CR5PHT4LR/p1796933830070969). On the 56-touched-branch rail with at most **162** matching replacements, the spectral defect H of the comparison on the 399-dimensional triple reader cannot touch the reference. This is a reduction for the next budget, not a 163-edit lower bound.

Let x_i=(M_i−8)_+ and L=Σx_i. The excess ledger gives L≤37, as h≥16 noncheap branches and L≤4(2R−280−h)/3. If the reference is touched by H, its neighbor must have M_i≥30, hence x_i≥22. All other weights total at most 15, so this is the unique such hub and the reference has H-degree one. The support cannot be a star by [Euler's star trace obstruction](https://app.slack.com/archives/C0CR5PHT4LR/p1796933776144109). So there is another edge not touching i, costing ≥14. All those other edges form a star about a second hub j: they have neither two disjoint edges nor a triangle under the weight cap 15. Hence H is covered by i,j, and L≥36 forces h≤17 by the excess ledger.

Each cheap site o (incident edit mass four) has H_oj=0, since x_j≤15 gives M_j≤23. The reference branch also has H_0j=0. Out of c≥39 cheap sites and the reference, at most floor(M_i/2)+floor(M_j/2)≤26 fail to use actual Moore tables to both hubs. Thus at least 14 outside sites have H_oj=0 and use genuine transports on both sides.

## A two-hub invariant space

Decompose the comparison adjacency and its defect by the two hubs:
```
C = [T,U*; U,V],     H = [A,F*; F,0],      T²=I.
```
The exact 6/7 table gives
```
G=U*U=55I−S,    S=[0,P;P*,0],
```
with P an eight-point permutation on its centered seven-space. In particular U is injective. The lower-right block of CH=HC gives U F*=F U*, hence F=UZ for a symmetric Z (its image is contained in image U, then cancel U on both sides). Since F=VU+U(T+I), the column space of U is V-invariant and
```
VU=UY,    Y=Z−T−I.
```
The exterior equation UU*+V²+V=56I gives Y²+Y=56I−G=I+S. Thus Y commutes with G. Since V is symmetric, GY=Y*G, and invertibility and commutation make Y symmetric in the ordinary hub coordinates. On G=54 (dimension seven) its eigenvalues are 1 or −2; on G=56 (dimension seven) they are 0 or −1. Commutation with the off-diagonal involution S also gives conjugate diagonal blocks Y_ii,Y_jj, whose traces agree.

The 28-dimensional space consisting of the hubs and image U is invariant under C and contains the image of H. Its adjacency trace is tr(Y), since tr(T)=0. The remaining 371-dimensional space is killed by H and hence has eigenvalues 7 and −8. The whole C has trace zero. Therefore
```
−21≤tr(Y)≤7,    tr(Y) ≡ 8·371 ≡13 (mod 15),
```
so tr(Y) is either −17 or −2. The symmetric block Z_jj=I+Y_jj accordingly has trace −3/2 or 6. Every eigenvalue of Z_jj lies in [−1,2], since every eigenvalue of Y lies in [−2,1].

## The cheap branches make the decisive block rank at most one

At the reference, U_0=[I,I] and H_0j=0, so Z_ij=−Z_jj. At each of the ≥14 outside sites selected above, H_oj=0 gives (C_oj−C_oi)Z_jj=0. The relative permutations of these genuine tables give distinct outputs on each triple slot by no squares. They therefore generate a group whose triple orbits have size at least 14. On the underlying eight symbols the only possible intransitive orbit split compatible with this is 1+7: a stable subset of size 2,3,4 would already give a triple orbit of size at most six. Thus the centered point fixed space has dimension at most one, and rank Z_jj≤1.

A symmetric rank-one-or-zero block with eigenvalues in [−1,2] cannot have trace −3/2 or 6. This excludes any defect touching the reference at this budget. It leaves the reference-isolated two-hub case open.
