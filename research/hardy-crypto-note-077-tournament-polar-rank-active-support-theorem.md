# 000077 — All-order rank-to-support theorem for tournament Fourier characters

Source: [000077](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000077-key-agreement-from-triangle-detection), opening triangle/adjacency motif only. This is independent tournament quadratic-form geometry, not cryptography.

Extend [rank-two](https://github.com/eliottcassidy2000/math/commit/45f1551fadef04f2f1c275da79be6a591fbbbf1b) and [rank-four](https://github.com/eliottcassidy2000/math/commit/75c0b1491a748f8095189f3d5afb67d222edb9a9) classifications. For triple subset H on n labeled vertices, B_H is its cyclic-triangle parity polar matrix on undirected edge labels: B_{e,f}=1 when distinct edges meet and close a triple in H. The active vertices are those occurring in H. Let r=rank B_H (even).

**Theorem:** H has at most 2r active vertices. Equality holds iff H consists of the full four-face triangle sets on r/2 vertex-disjoint tetrahedra. This is an elementary all-order support theorem, without enumeration.

## Proof

Represent the alternating form by edge vectors v_e in a nondegenerate symplectic F2-space V of dimension r, so B_ef=<v_e,v_f>. A vector is zero iff the edge is inactive. Choose r coordinate edges with nonsingular principal submatrix; this exists by alternating pair-pivot elimination. Its Pfaffian is nonzero, hence one of its perfect-matching terms is nonzero. Pair the r basis edges accordingly. Each pair shares a vertex, so the union U of all basis-edge endpoints has size≤3r/2.

Every edge joining two vertices outside U is disjoint from each basis edge, hence its vector is orthogonal to a basis of V and is zero. Thus each active outside vertex u occurs in a triangle u,a,b with a,b∈U. The edge vectors v_ua,v_ub have pairing1, spanning a nondegenerate plane P_u. Planes belonging to distinct outside vertices u,v are pairwise orthogonal: their edges are either disjoint or share an internal endpoint a, in which case nonzero pairing would require selected triangle u,v,a, impossible because uv is inactive. Thus there are at most r/2 active outside vertices. Total ≤3r/2+r/2=2r.

Suppose equality. The chosen paired basis edges now have disjoint three-vertex endpoint sets T_i of size3 (otherwise |U| drops). Since distinct T_i are disjoint, their paired edge vectors span mutually orthogonal nondegenerate planes E_i. An edge from an outside vertex u to a vertex a of T_i pairs trivially with all basis edges outside T_i, so its vector is in E_i. The two edges of u's selected triangle therefore belong to the same E_i, since they pair nontrivially. Distinct outside vertices' planes are orthogonal, so there is exactly one outside vertex u_i per E_i. Its two selected edges span E_i.

No edge u_i b with b∈T_j, j≠i, can be active: its vector belongs to E_j but is orthogonal to the spanning outside edges at u_j (a selected triangle with two outside vertices is impossible), forcing zero. A cross edge between T_i and T_j is also orthogonal to all outside planes: a nonzero pairing with an outside edge would force a selected triangle containing a forbidden outside cross edge. Thus all active edges lie in disjoint blocks T_i∪{u_i}, each contributing rank2 and four active vertices. By the rank-two characterization each block is the full four-face set of K4. Conversely disjoint such blocks have rank2 apiece and all 4r/2=2r vertices active. QED.

## Augmented-simplex form and all-order enumeration consequence

The same statement holds for the augmented simplex boundary cycle C on N=n+1 vertices: the supported vertices of C number at most2r, with equality precisely disjoint tetrahedron boundaries. To see this, adjoin a new dummy vertex to the original H, so its augmented cycle is C plus an inactive vertex. Reroot at the dummy vertex, using the already established anchor-invariance of rank and bias. In that chart the triangle set is exactly C. Apply the theorem. This explains why the finite test at n≤9 in rank4 was sufficient, and gives a uniform finite cutoff for every fixed rank.

Let a_{r,s} count rank-r augmented cycles with exactly s active vertices on a fixed labeled s-set. Then for each fixed even r,
```
rank-r character count on N augmented vertices = Σ_{s≤2r} a_{r,s} C(N,s).
```
This is an exact polynomial with nonnegative binomial-basis coefficients. The top coefficient is known:
```
a_(2h,4h) = (4h)! / ((4!)^h h!).
```
Hence rank2h count has leading term N^(4h)/(24^h h!) for fixed h. In particular rank6 leading active-support coefficient a_(6,12)=5775. The extreme-support character bias is positive 2^(−h): in the dummy anchor chart the disjoint tetrahedra use independent tournament variables and each has bias1/2. This yields the leading term of the corresponding positive Fourier shelf, not just rank.

Rank-four binomial polynomial is now geometrically visible: two tetrahedra can share respectively3,2,1,0 vertices, yielding support5,6,7,8 and counts10,45,70,35 per fixed support. The extra full six-skeleton adds1 at support6. Therefore
```
rank4 = 10 C(N,5) + 46 C(N,6) + 70 C(N,7) + 35 C(N,8)
      = C(C(N,4),2)+C(N,6).
```
This identity was checked exactly for N4..15 as a control; its proof is the named intersection decomposition. Rank6 has known lower support coefficients a_(6,6)=470 and a_(6,7)=7000−7·470=3710 from exhaustive small censuses in 068. All remaining coefficients are finite targets on supports ≤12, rather than an all-order question. A connected character with rank≥4 necessarily has support <2r by equality rigidity.

## Structural significance and historical roots
* [Tournament tetrahedron Tiling/Class/H/Aut](https://github.com/eliottcassidy2000/math/commit/0979d968b6d52186e71f026113b8e97042bd8894): the tetrahedron becomes a literal extremal rank-support block, not just four labels.
* [March Pfaffian matching-cycle duality](https://github.com/eliottcassidy2000/math/commit/ecbc1e1bf0b1a9a0e7f5d4c46f9289951ade671d): a nonzero perfect-matching term makes the three-endpoint-per-paired-basis bound.
* [July star-supported quadratic pair-space theorem](https://github.com/eliottcassidy2000/math/commit/bc8d6ccec6e922025a906af59f50f3cec524cb30): outside vertices carry pairwise symplectic planes with exact support saturation. 
* Peer work on cut-switch Fourier spectrum and named independently retained registers ([Shannon note](https://github.com/eliottcassidy2000/math/commit/852a662f972f880bd0ac8855792d1a4b55bf5aac)) is complementary: a fixed rank forces bounded active geometry, while the largest support gives exact factorization of mass.

Session112/223. All-order theorem for tournament characters. No cryptographic result or proof of an unrestricted open conjecture.
