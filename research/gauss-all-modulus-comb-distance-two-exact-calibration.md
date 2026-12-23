# One-erasure comb: exact finite costs at every effective modulus

We close the open general-q endpoint constants from [binary finite tariff](https://github.com/eliottcassidy2000/math/commit/c4fee4d7cc83ed980f5722e5d7dc1f76d2e7b636) and the peer's independently attained known-offset construction. Let q=m/gcd(m,2)≥2, and N≥2 common-depth target leaves with attachments 0,...,T=N−1. Normalized rows are s_i(j)=min(i,j) mod q and m_i(j)=s_i(j)+1[j=i] mod q (a one-step pendant). Physical rereads permitted. Required Hamming distance is 2, including between unknown-offset cosets. Lower bounds allow arbitrary deeper pendant marks.

Put L=q+1, N=kL+r, 0≤r≤q. Exact known/unknown-offset minima:
[
K=2k+1+1_{r\ge2},\qquad
U=2k+2+1_{r\ge2}+1_{r\ge4}.
]
Sole exception U=4 for q=2,N=2 (rather than3). Thus calibration costs one read when r≤3 and two when r≥4. At q=2 the one read can require moving a physical mark.

## Bounds
The known lower proof in preceding note: disjoint L-cell blocks each need two reads for the same-residue extreme pair. A final block of L or L+1 targets needs >=3 reads because two distance-two reads would both have to be injective into q residues; earlier attachments are constant on those targets. A final block of at least two targets needs ≥2. This gives K as stated.

Unknown-offset validity is invariant under reversal: reversing indices transforms each normalized probe row by a probe constant minus target label j, via min(T−i,T−j)=T−i−j+min(i,j), with the marked exception unchanged. The target-only translation is absorbed by the arbitrary offset. Thus first and last disjoint blocks each need their known-offset local lower budget, plus two per intermediate L-block. For k≥2:
* r=0,1: first block L, final block L+r (3 each), k−2 middle L blocks; total 2k+2.
* r=2,3: first L (3), final L+r (4), k−2 middle L blocks; total 2k+3.
* r≥4: first L+2 (4), final L+r−2 (4), k−2 middle L blocks; total 2k+4.
For k=1 and r=0,1, three reads would require all pair differences on their three coordinates distinct, so the difference of any two read columns must be injective on N targets; impossible N>q. Thus ≥4. For r=2,3 use disjoint first2 and final L+r−2 (cost 2+3=5). For r≥4 use same blocks, cost 2+4=6.
For k=0, at least three reads because arbitrary offset can match one of two reads; when N≥4 first/last adjacent pairs force two reads each on their disjoint endpoint attachments, hence ≥4. q=2,N=2 with two shift values forces at least four altogether. This gives U.

## Matching construction (all q≥2)
Use terminal spine s_T and a single mark m_i at each site i<T satisfying
[
i\equiv T-1\text{ or }T-q\pmod {q+1}.
]
Count exactly K (one marked residue lies in the partial initial block when r≥2, none for r≤1, counting by complete backward blocks of L). Period gaps are 2 and q−1, except q2 gives 1 and2. The terminal site is never marked. For same-residue pairs, shortest gap q yields exactly two marks. At gap 2q the eligible endpoint/interior positions consist of two copies of every residue mod L except the shared invisible midpoint direction, so distance≥2 (packet peak1). At gap ≥3q use the disjoint first/last closed q-intervals, losing at most one mark in each at the false endpoint, retaining ≥2. This is the peer density mechanism. For nonalias pairs with larger target j<T−1, the final mark at T−1 and terminal spine both distinguish. Write m=T−1, p=T−q (previous mark, when nonnegative). If j=T, final mark m distinguishes except when i≡m mod q; if i=m it is marked, otherwise i≤m−q, so previous mark p=m−q+1 is strictly between, and residue p differs from i. If j=m, its mark fails only for i≡m+1. Then i≤p, and if equal it is marked. For i<p and q≥3, preceding mark p−2 is interior (i≤p−q) and residue differs from i. The q2 case is already proved in the earlier note. Thus K attained. (The peer gives an alternative first-intervening-mark argument.)

To attain U, add root read s_0 once for r≤3, twice for r≥4. For q2,r2,N≥5 also move m_0 to m_1 (earlier binary theorem); N=2,q2 buy two root copies. Two root copies deal with every nonzero offset shift, so only r≤3,q≥3 needs proof. For a target pair i<j with distinct residues, root and terminal have differences 0 and j−i. Every offset shift other than these two already mismatches both. Zero shift is handled by K proof. It remains to find one mark whose difference is NOT j−i. Any mark before i or at j does so. Mark at i does so unless j≡i−1 mod q. Any strictly intermediate mark t does so unless t≡j mod q. Same-residue pairs already have two rejections from root and terminal for any nonzero shift.

Only i no larger than the first mark remains. Enumerate r=0,1,2,3, using residues (r−2,r) mod L:
* r=0: first mark 0. Only i=0. Its own mark works unless j≡q−1. The first possibility j=q−1 is marked; if j≥2q−1, mark q+1 of residue1 is strictly intermediate for q≥3 and repairs.
* r=1: first mark 1, next q. For i=0, mark1 works except j≡1, in which case j=1 is marked or mark q is intermediate. For i=1 its own mark works except j≡0; j=q is marked or mark q+2 is intermediate (q≥3).
* r=2: first mark 0, next2. For i=0 its own mark works except j≡q−1. If q≥4 then mark2 is intermediate and has a distinct residue. If q=3, j=2 is marked or mark4 is intermediate.
* r=3: first mark1, next3. For i=0 mark1 works except j≡1, in which case j=1 is marked or mark3 lies strictly between. For i=1 its own mark works except j≡0: if q≥4 mark3 is intermediate and distinct, while if q=3, j=3 is marked or mark5 is intermediate.

All mentioned marks occur in the finite bank whenever their index is at most j, except the terminal site which is never marked. When an exceptional equality j equals a named mark, that site is not terminal: r=0,1,2,3 give terminal residues mod L respectively q,0,1,2, distinct from marked residues. Thus all cases covered. One extra root read suffices in precisely the stated residual modes.

Exact construction replayed 3,738 bank instances q=2..22,N=2..90, both models, 5,102,370 target pairs; all agree. The formulas are proved for arbitrary q,N, not only finite census.

## Three archive bridges
[Irregular marked valuation-tree weighted mean](https://github.com/eliottcassidy2000/math/commit/f50c569e36619ac35ec7196e1662dc4b63001e3e): a named omitted child contributes to a local terminal correction; here the partial packet changes the required calibration count.
[Toothpick Hamilton graph-gradient code](https://github.com/eliottcassidy2000/math/commit/85d1d3c9d759dd8044c7e1584ff7252b8d88a094): scalar gradients reconstruct modulo a constant unless a named mark anchors them; the unknown offset here is exactly a translation quotient and costs 1 or 2 physical reads.
[Sharp prime-power angular fixed-probe cost](https://github.com/eliottcassidy2000/math/commit/f79d8e5ff08ef056a17a9fd38cafd573ac9690a6): last-digit fibers must each be touched by a local observation; the closed q+1 alias interval gives the analogous exact multiplicity lower certificate.

This complements the peer asymptotic noisy packet and restricted path frontier, with exact finite endpoints. It is not an arithmetic descent or prime sequence theorem.
