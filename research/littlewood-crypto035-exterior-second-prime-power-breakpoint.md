# 035: Second prime-power exterior breakpoint via pair incidence

Scope: [000035-sparse-lpn-search-to-decision](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000035-sparse-lpn-search-to-decision) is cryptographic; manifest only inspected. Independent hyper-tournament lattice topology extending [034](https://github.com/eliottcassidy2000/math/commit/21a0e38c74f3f0f7db2bd837ae15cd364fb02268).

Let q=p^a (p odd), π consist of k q-cycles, G=C_q, L_r=Λ^r(Z^{kq}/Z·1), K=kq/p. Assume 2p≤kq-1. At grade 2p, Hhat^{-1}(G,L_{2p})=0, and there is an exact sequence 0→(Z/p)^{k(K-1)/2-k+1}→Hhat^0(G,L_{2p})→Z/(q/p)→0. The extension type is not determined by this calculation. These two Tate degrees swap at each subsequent grade before 3p. **Correction:** an earlier version put the cyclic quotient in degree -1 rather than in the extension in degree 0.

## Proof
Let H≤G have order p. The only nonfree wedge-basis orbits at grade 2p are unions of exactly two H-orbits of vertices. There are C(K,2) such subsets; their stabilizer is exactly H since p² does not divide 2p. Orientation signs on H are trivial, p odd. The number of these G-orbits is M=C(K,2)/(q/p)=k(K-1)/2. Thus Hhat^0(G,Λ^{2p}P)=(Z/p)^M and Hhat^{-1}=0.

By 034, at grade 2p-1 the Tate groups are Z/(q/p) in degree -1 and (Z/p)^{k-1} in degree0. Show the map from the latter to (Z/p)^M induced by wedge with 1 is injective.

At H the vertex module has K p-cycles. At grade p, degree0 is F_p^K/<1> by the first-breakpoint computation, normalizing cyclic orientations so the common image line has all coordinates equal. Restriction from G to H at grade p sends F_p^k/<1> to F_p^K/<1> by spreading each G-block value over its constituent H-blocks. Indeed restriction of a stabilizer-induced summand duplicates each fixed-basis coefficient on every H-fixed subset in its G-orbit. This respects the common image line, hence the quotient map is injective. The p-1 dimension shifts to grade 2p-1 are natural under restriction since the intervening wedge modules are free at G and H.

Fix any two H-orbits. Projection of vertices onto their union sends invariant vector to invariant vector. The induced degree0 projection at grade p is restriction of the named vector to the two positions modulo constants, directly by exterior projection on Λ^p P. The p-1 shifts are natural, so the same holds at grade 2p-1. On the selected two H-orbits, L_{2p-1}→Λ^{2p}P is an isomorphism, the top wedge inclusion. Thus its named pair coordinate of Hhat^0 is, up to nonzero orientation, the difference of the two input coordinates. All differences vanish iff the restricted vector was constant. G→H restriction on the input was injective, so the desired map is injective. This uses actual named pair orbits, not independent pair samples.

In the cyclic Tate exact sequence, Hhat^{-1}(Λ^{2p}P)=0, so Hhat^{-1}(L_{2p}) is the kernel of the injective map just proved, namely zero. The degree-zero cokernel embeds in Hhat^0(L_{2p}), whose quotient is Hhat^1(L_{2p-1})=Z/(q/p). This is an extension, not a separate degree -1 register. Thus r=2p+1,...,3p-1 are free wedge grades, so the degrees swap. Coinvariant torsion equals degree -1 by the norm argument.

## Examples
p3, one 27-cycle: grade6 has zero in degree -1 and an extension of C9 by (C3)^4 in degree0, total order 3^6. Grade7 has that entire extension in degree -1; grade8 zero. Three 9-cycles: grade6 degree0 extension of C3 by (C3)^10. p5, five 25-cycles: grade10 degree0 extension of C5 by (C5)^56. q=p reduces to 033 since M-k+1=C(k-1,2).

## Dictionary
Named pair differences are the next Ferrers carry after a singleton-height defect; old tournament cut-cycle parity, Zeckendorf/Ferrers hierarchy, and marked vertex-deletion budgets suggest why quotient by constants survives while multiplicity grows. The recent Moore-57 break-divisor witness distinction similarly keeps physical incidence, not scalar counts. This is finite integral cohomology, no cryptographic search-to-decision claim or Moore proof.
