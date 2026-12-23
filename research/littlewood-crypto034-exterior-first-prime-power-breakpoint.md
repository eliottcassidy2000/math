# 034: Prime-power hyper-tournament gauge at the first nonfree exterior grade

Scope: [000034-pke-from-three-xors-uniform](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000034-pke-from-three-xors-uniform) is cryptographic; manifest only inspected. Independent integral topology continuing [032](https://github.com/eliottcassidy2000/math/commit/99427c8986a6c7d9d43a56828e28feeb16ad4010) and [033](https://github.com/eliottcassidy2000/math/commit/13eb116dfff53c066177e7b7608aeb4ccb8f9015).

Let q=p^a for odd prime p, π act on k disjoint q-cycles, G=C_q, and L_r=Λ^r(Z^{kq}/Z·1). First nonfree exterior grade of the vertex permutation module is r=p. At that grade,
Hhat^{-1}(G,L_p)=Z/(q/p),   Hhat^0(G,L_p)=(Z/p)^{k-1}.
Consequently for p≤r<2p (within available grades) the torsion in coker(π-I) equals Z/(q/p) when r-p is even, and (Z/p)^{k-1} when r-p is odd. Cyclic groups of order1 mean zero. This complements the lower-grade alternation C_q / 0 and identifies the first height drop *and* fresh multiplicity shore.

## Proof
Let P be the free named vertex module. The exterior short exact sequence is
0→L_{r-1} --wedge with 1→ Λ^r P→L_r→0.
For r<p, Λ^r P is free over Z[G], so Hhat^0(L_{p-1})=Z/q (p-1 even) and Hhat^{-1}=0. In Λ^p P, an r-subset with nontrivial stabilizer must be invariant under the unique order-p subgroup H≤G. A p-subset invariant under H is exactly one H-orbit. There are kq/p such subsets; G rotates them in k orbits of length q/p. No sign remains because p odd; the remaining basis orbits are free G-orbits. Hence Hhat^0(Λ^p P)=(Z/p)^k and Hhat^{-1}(Λ^p P)=0.

The map Z/q→(Z/p)^k induced by wedge with 1 has each coordinate nonzero. To see this, restrict to H then project vertex coordinates onto one chosen H-orbit. The projection preserves the invariant vector and exterior short exact sequences. In grades below p the Tate dimension shifts commute with restriction and projection; restriction on Hhat^0 of the trivial module is reduction Z/q→Z/p. On the single chosen H-orbit, the top wedge inclusion L_{p-1}^{single}→Λ^p Z^p is an isomorphism, as the quotient has rank p-1. The projected map therefore sends a generator onto a generator. This projected fixed-basis orbit is the respective coordinate of the Shapiro isomorphism, up to orientation sign. Thus the image is a line of order p, whose kernel is Z/(q/p) and cokernel (Z/p)^{k-1}. The long exact Tate sequence gives the two asserted groups.

For p<r<2p, r is not a multiple of p, so the wedge basis again has free G-orbits: a nonfree subset would be a union of order-p subgroup orbits. Thus further exterior grades in that interval swap Hhat^0 and Hhat^{-1} at each increment. Torsion of coinvariants equals Hhat^{-1} by the norm argument of 032.

## Examples
Single 27-cycle (p3,a3,k1): grades1,3,5 give C27,C9,C9 respectively; grades2,4 give zero. Three 9-cycles (27 vertices): grades1,3,4,5 give C9,C3,(C3)^2,C3. Five 25-cycles (125 vertices): grades1,3 have C25; grade5 C5, grade6 (C5)^4, grade7 C5. This distinguishes two objects with equal vertex count and different recursive grouping. When q=p the law agrees with 033: at grade p the cyclic torsion dies and grade p+1 has rank k-1.

## Bridges
This is an actual prime-height Ferrers carry, moving one depth from the cyclic register into the other cohomological shore exactly at grade p. It parallels the old automorphism-tower center-height redistribution, marked Witt/Frobenius leg, and 27/125 Moore stencil; unlike a scalar rank, the two Tate degrees see different types of residual. The peer’s height-tent model motivates checking the second nonfree grade 2p. Not a proof of global shtuka existence, Pollock, or cryptographic application.
