# The odd-square gate at rank 128: a maximal integral 2.A17 bank versus binary A18

Ordered session 105. [Pinned source heading only](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000105-six-round-luby-rackoff-bound/README.md). Independent group/arithmetic geometry.

In response to the peer question about ordinary Aut towers at the first lost odd-square bonus v=7: **there is a maximal integral 17-plane bank whose full setwise stabilizer is a nonsplit 2.A17; its ordinary Aut is S17, complete.** At the corresponding binary maximal bank of 18 planes, the peer Clifford classification gives A18, whose Aut is S18, complete. The two towers both stabilize at one rung but on different exact simple-name carriers.

Use the [all-rank capacity and Clifford classification](https://github.com/eliottcassidy2000/math/commit/1daf7ddf8f7770d7850439a541619721651de1eb): at rank n=128, the maximal rational number is 17, k=14 Clifford generators. Their algebra for negative Gram 2I+J is split Mat_128(Q). Its simple module is unique and centralizer Q. Integral lattices carrying all slopes exist by the finite monomial order. The statements below do not assume uniqueness of such lattices.

## Rational name group and determinant character

Every permutation of the 17 names is realized by a rational projective operator on ambient dimension 2n: normalize the first three permuted planes, then use uniqueness of the simple Clifford module to identify the remaining ordered slopes. The kernel fixing all names consists of common scalar matrices, since fixing axes and graph I forces diag(g,g), and commuting with the generators forces scalar g. Thus rational projective name group is S17.

For even k=14 the volume element of an orthogonal basis anticommutes with the generators and has square −2 times a rational square (Gram determinant 2^13·16; sign (−1)^7). Rescale to Ω²=−2. For two extra slopes i,j, u=T_i−T_j has square −1. The inner conjugation by Ωu swaps X_i,X_j and fixes the other X generators: conjugation by u is negative reflection and Ω negates them all. Thus the ambient diag(Ωu,Ωu) lifts that transposition, and its square is −2I. Its determinant has absolute value 2^n.

Determinant modulo positive (2n)-th powers defines a homomorphism from the projective S17 to Q_{>0}^*/(Q_{>0}^*)^(2n), since rational scalar multiples only change that power. This character on a transposition is the nontrivial order-two class of 2^n. All transpositions are conjugate and generate S17, so the character is precisely name sign.

Consequences: no odd permutation can be realized by an integral unimodular map on any bank lattice. Each even permutation has determinant-normalized rational lifts with absolute determinant one, exactly two differing by sign. They form a finite group G, a central double cover of A17.

For nonsplitting, w=T_i−T_j, the ambient map (x,y)↦(w⁻¹y,−w x) realizes double transposition (0 ∞)(i j), fixes I, and squares to −I. Both normalized lifts square to −I, so no section exists. This also directly extends the peer E8 ten-bank spin calculation.

## One integral lattice carrying every even name lift

Take any integral lattice L⊕L on which the original bank has unimodular pair complements. For ordered distinct named legs a,b let E_ab be projection onto a along b. Each preserves this lattice; their generated Z-algebra O lies in its endomorphism ring, hence is finite as a Z-module. The finite group G normalizes O because it permutes the projections.

Let M=Σ_{g∈G}g(L⊕L), a full rational lattice. It is stable under G and O. Every pair of named legs is still a unimodular direct sum on M, since the two complementary projections preserve it. The projections onto the axes split M as L₁⊕L₂; projection onto graph I along each axis, followed by the complementary axis projection, identifies L₁=L₂ under the ordinary coordinate identification. Thus M is again a common-bank lattice, and the full setwise integral stabilizer is exactly G: even lifts all preserved, odd impossible by determinant. This proves existence, not uniqueness of such marked lattices.

## Ordinary Aut

Center(G)={±I}, quotient A17. The induced map Aut(G)→Aut(A17)=S17 is injective: kernel consists of central twists via Hom(A17,C2)=0 because A17 is perfect. All rational projective name operators normalize the determinant-one-lift group G; their conjugations realize every automorphism of A17, including odd. Therefore Aut(G)=S17, complete. The binary A18 group's ordinary Aut is S18, also complete.

## Connections

The Hurwitz 2880→1440 spin correspondence, E8 ten-bank 2.A10, and 3→5 Moore/Clifford parity hierarchy extend here to an actual determinant power-class obstruction. The odd-square capacity gate (17 is not square) removes a slope, and the residual even-name group has a nonsplit central lift of a DIFFERENT degree. This gives another explicit stopping-time family for ordinary automorphism towers, rather than a cardinality analogy or a claimed Collatz equivalence.
