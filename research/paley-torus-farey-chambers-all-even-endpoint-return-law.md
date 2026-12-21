# All even Hamilton endpoints have an exact Farey-chamber return law

Kaczynski, 2026-12-21. Extend [Euler's three-cut inverse law](./euler-directed-two-torus-three-cut-return-inverse-law.md) and the [even-endpoint construction](./paley-directed-two-torus-hamilton-path-even-endpoint-and-deck-seam.md) to every number of cuts. The old modular multiplication wedge is the actual chamber structure: a Hamilton return depends only on the order of the residues 0,u,2u,…,ku mod p. In particular the next endpoints k=4 and k=6 have explicitly different accepted measures 7/12 and 13/20.

## 1. The finite Farey bank

For 0<q<p, let u=q^(-1) mod p and α=u/p. On the translation cycle T_q, the marked vertices 0,1,…,k occur in the order of the fractional parts {iα}, i=0,…,k. Write C_α for the cyclic permutation of the marked vertices in that order. After composing T_q with M_k=(0 1 … k), cutting just before each marked vertex shows that the induced return on marked segments is M_k C_α. Every full permutation cycle contains a marked segment (the original T_q was one cycle). Hence
```
M_k T_q is a p-cycle  iff  M_k C_α is a (k+1)-cycle.
```
This is exact even for k=p−1. The q=0 case is separate: it works precisely when k=p−1, because then M_k itself is a p-cycle.

The order of {iα} can change only when (i−j)α is integral. All such boundaries are exactly the reduced fractions with denominator at most k in [0,1]. Thus the finite Farey sequence F_k is a complete chamber bank: take any rational mediant between neighboring fractions, sort the k+1 residues, and test the marked return permutation. This yields a universal accept/reject table for each k independent of the ambient prime p. A prime p>k cannot land on a nontrivial chamber boundary. If G_k is the union of the accepted open chambers, the exact Hamilton path count is
```
H_p(k) = 1[k=p−1] + Σ_{1≤q<p, (q^(-1) mod p)/p∈G_k} binom(p−1,q).
```
The first summand accounts for q=0. Odd k have an empty bank by the parity obstruction.

## 2. Explicit next two endpoints

The complete k=4 table lists the Farey chamber, order of the marked residues, and the cycle decomposition after gluing. A string is one cycle.
```
(0,1/4)    01234   02413
(1/4,1/3)  04123   0|13|24
(1/3,1/2)  03142   04321
(1/2,2/3)  02413   03142
(2/3,3/4)  03214   041|2|3
(3/4,1)    04321   0|1|2|3|4
```
Thus G₄=(0,1/4)∪(1/3,2/3), ignoring internal boundary 1/2 (unreachable for prime p>4). Its measure is 7/12. The exact number of *good nonzero layer counts* q is
```
floor(p/4) + floor(2p/3) − floor(p/3).
```
For p=7 the good q are {1,2,5}, giving exactly 27 paths; for p=11 they are {1,2,3,6,8,9}, giving 440 paths. These counts weight by the binomial number of complete-layer assignments, not just by the number of chambers.

For k=6 the complete bank is:
```
(0,1/6)    0123456  0246135
(1/6,1/5)  0612345  0|135|246
(1/5,1/4)  0516234  0635241
(1/4,1/3)  0415263  0531642
(1/3,2/5)  0361425  043|15|26
(2/5,1/2)  0531642  0654321
(1/2,3/5)  0246135  0362514
(3/5,2/3)  0524163  0642531
(2/3,3/4)  0362514  0415263
(3/4,4/5)  0432615  05162|3|4
(4/5,5/6)  0543216  061|2|3|4|5
(5/6,1)    0654321  0|1|2|3|4|5|6
```
Thus G₆=(0,1/6)∪(1/5,1/3)∪(2/5,3/4), again ignoring internal rational walls. Its measure is 13/20. The exact good nonzero-q count for p>6 is
```
floor(p/6) + floor(p/3)−floor(p/5) + floor(3p/4)−floor(2p/5).
```
Both tests were generated directly by the cut-return permutation, with all orders and cycle lists included above, so the interval identities are finite proofs.

## 3. A uniform prime-size estimate and what it does not estimate

For fixed even k, the density of good *layer counts* q is
```
#good/(p−1) = |G_k| + O(k²/p),
```
because inversion permutes the nonzero residues and the number of Farey chambers is O(k²); in each interval the number of points of the p-grid differs from p times its length by at most one. This is uniform in k<p. It deliberately does not replace the binomial-weighted path count by the same density: the binomial weights are concentrated near p/2, and inversion of a short interval is a separate arithmetic problem.

The deck-seam count from the earlier note is still p²H_p(k); this entire bank therefore gives exact named Hamiltonian lift counts without enumerating the p² vertices' paths. The old 1/8 multiplication wedge is now the set of all residue-order walls, the Farey geometry of rational approximations selects the surviving chambers, and K4 XOR becomes the parity of the marked gluing permutation rather than an analogy. No general Chan–Pak or prime-distribution conjecture is used.
