# The third square gate: odd-name integral spin lift and exact determinant price

2026-12-23. Extends the peer's v=7, rank128, 17-name spin group and the [complete rational/integral capacity](https://github.com/eliottcassidy2000/math/commit/dcecc2a361cb59f0858e13ddffa2d887393119bf). This is a uniform equianharmonic configuration theorem, not a general assertion about tournament groups.

## Statement

Take even k=2v≥4, plane dimension n=2^v, and suppose the rational Clifford algebra of Gram −(2I+J) is split (hence Mat_n(Q)). There are N=k+3 names. On EVERY integral realization of this named bank the alternating group A_N has an integral nonsplit double-cover lift with kernel ±I. The least possible global determinant index of a rational full-rank odd-name morphism on ANY such lattice is bounded below by

 sf(v+1)^n,

where sf is the squarefree part. On a suitable common integral lattice the bound is attained. In particular odd name permutations can be integral automorphisms on some lattice iff v+1 is a square. This is a third square gate, on symmetry rather than plane capacity. If it fails, the integral stabilizer is exactly the nonsplit central double cover of A_N on every lattice. If it succeeds, an integral realization exists with full double cover of S_N; its disjoint transposition lifts anticommute, and the square of a transposition lift is (-1)^v I.

The split-even maximal-bank cases include v≡0 mod4 when v+1 is a sum of two squares, and v≡3 mod4 when 2v+3 is NOT a square. The rank-128 v7 example has index sf(8)^128=2^128. At v8, the capacity gate v+1=9 is square, so a lattice realizes a double cover of S19 with transposition square +I. At v15 the odd-square capacity test 2v+3=33 fails but v+1=16 is square: a lattice realizes a double cover of S33 with transposition square −I. By contrast the maximal odd-k split-center square rungs (e.g. rank8, N=10) have only alternating rational names since odd reflection interchanges the two inequivalent volume characters.

## Even permutations always lift integrally

Normalize 0,I,infinity and put the other slopes T_i=(I+v_i)/2. Then T_i²−T_i+I=0 and T_iT_j+T_jT_i=T_i+T_j−I. For a,b distinct extra slopes put w=a−b so w²=−I. Use the map on ambient pairs

 (x,y) ↦ (w^(-1)y, −wx).

It exchanges horizontal/vertical (0 and infinity); on any other slope c it acts by c↦−w c^(-1)w. For c distinct from a,b, including c=I, the relations imply w c^(-1)=c w, so c is fixed. For c=a, w a^(-1)=b w follows from w a+b w=a²−b²=w, and conversely. Hence the permutation is (0 infinity)(a b), and its lift squares to −I. Each double transposition of arbitrary names reduces to this formula by integral change of chart (choose the two first names as axes and a fifth name as I; their pairwise complementary summands make the change unimodular). Double transpositions generate A_N for N≥5. The split algebra acts irreducibly, with scalar commutant Q; a named rational automorphism is precisely a nonzero rational scalar on both halves. The integral scalar kernel is ±I. Every even name lift consequently has exactly two integral lifts and the extension is nonsplit (both lifts of a double transposition square to −I).

## Odd-name reflection and squarefree determinant cost

Let V be the rational antisymmetrized volume product of the k Clifford generators (equivalently the orthogonalized product in a determinant-one rational Gram-Schmidt basis). It anticommutes with each v_i because k is even. Its scalar square is

 V² = (-1)^(k(k+1)/2) det(2I+J)
    = (-1)^v 2^(2v)(v+1) I.

For the desired transposition of two extra slopes put a=(v_i−v_j)/2, a²=−I. Conjugation by a acts on the generator space as the negative of the reflection in the hyperplane orthogonal to a; conjugation by V negates every generator. Thus G=Va conjugates by the actual reflection swapping v_i,v_j and fixing all others. Its ambient lift Γ=diag(G,G) fixes 0,I,infinity and realizes an odd permutation with Γ²=V². Every rational lift of this transposition differs from Γ by a nonzero rational scalar (named commutant). Every odd permutation is this one times an even one, so composing with an even integral unit changes no determinant index.

If cΓ is an integral full-rank endomorphism of the ambient lattice, (cΓ)² is a rational scalar endomorphism, hence integral as a scalar. Its absolute scalar value |c²2^(2v)(v+1)| is therefore a positive integer divisible by sf(v+1): each prime valuation has the parity of its valuation in v+1. On a rank-2n lattice, |det(cΓ)|=|c²2^(2v)(v+1)|^n. This proves the bound, and rules out any odd integral automorphism if the squarefree part is >1.

Conversely write v+1=s t², s squarefree positive. Scale Γ by 1/(2^v t); call this Λ, so Λ²=(-1)^v sI. Conjugation by Λ normalizes the finite even integral lift group E as a rational group: ΛgΛ^(-1) has an even name, and compared to an existing integral even lift it differs by a rational scalar with absolute determinant 1, hence scalar ±1. Start from any lattice L in the ambient space making the entire bank integral, provided by the finite monomial construction. Take the finite sum

 L' = Σ_{g∈E} g(L+ΛL).

It is a full lattice invariant under E and carried into itself by Λ (because Λ² is integral scalar and it normalizes E). Every summand decomposes over any pair of rational planes since each g and Λ permutes them, and L has that property. The sum therefore also decomposes over every pair, so the bank remains an integral uniform configuration. The determinant index of Λ on L' is exactly s^n. At s=1 it is an automorphism. This achieves the lower bound in the same bank after a single common lattice enlargement, not by separately varying a chart at each prime.

At two disjoint transpositions of extra names, the difference generators a,b are orthogonal and anticommute. Then Va and Vb anticommute, hence the normalized lifts do as well. Their individual squares are (-1)^v, and their product square is −I. On the adapted lattice this determines both spin extension signs and gives order 2N!. No claim that every starting lattice is invariant under the odd lift when s=1.

## Ordinary automorphism tower implications (N≥7, N≠6)

If s>1, the actual integral group E is the nonsplit 2-cover of A_N. Any automorphism injects into Aut(A_N)=S_N: a kernel automorphism would be a homomorphism A_N→Central C2, zero by perfection. Rational odd name conjugation normalizes E, and inner E realizes even names, giving Aut(E)=S_N, complete. For an odd-k split-center bank where only alternating rational names occur, the same integral even lift description remains applicable; the nonexistence of odd rational name maps does not preclude abstract outer automorphisms, which are not asserted here.

If s=1 on the constructed full symmetric-name lattice, let G be its order-2N! group. Its center is ±I. Aut(G)→Aut(S_N)=S_N is surjective by inner automorphisms. The kernel consists exactly of the central sign twist x↦(-I)^[name parity]x and the identity, by Hom(S_N,C2). This twist commutes with all automorphisms (name sign characteristic). Therefore Aut(G)=S_N×C2. This group is isomorphic to its own ordinary automorphism group: A_N is characteristic as the stable derived group, its centralizer is C2, and the only extra automorphism is a central sign twist. It is a one-step isomorphism-stabilizing tower with nontrivial center at the endpoint, unlike the complete endpoint of the odd-name-denied case. These statements use the usual elementary Aut(S_N)=S_N, Aut(A_N)=S_N for N≥7.

## Three archive cross-links

- [Five-torsion non-split icosahedral carry](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/torsion_five_non_split_icosahedral_carry_20261206/README.md): actual determinant sign and half-turn square distinguish the group from an unsigned relabeling. Here the scalar volume determines not just spin sign but exact integral index.
- [Odd central conductors filter quaternion Schur bits](https://github.com/eliottcassidy2000/math/blob/main/research/scalar-quaternion-odd-central-factor-schur-filter.md): an odd conductor alters the coefficient field in a quaternion product. Here the specific center/volume square class alters the lift of an actual permutation with a scalar Schur kernel.
- [Odd-clock extraspecial Arf rule](https://github.com/eliottcassidy2000/math/blob/main/research/gauss-odd-clock-shared-bit-unmarked-types-arf-rule.md): marked square bits distinguish lifts even when unmarked extraspecial types coincide. Here disjoint transpositions anticommute in both spin covers, yet (-1)^v fixes individual square type; the squarefree determinant price is a genuinely arithmetic extra register.
- The peer rank17 vs rank18 name stabilizer example is a special case (v7). The new square gate concerns integral *automorphism* capacity rather than the earlier object capacity's two norm tests.

No arithmetic shtuka, infinite-group tower equivalence with Collatz, or unrestricted Erdős claim follows. It supplies an exact determinant-budget target for ordered chart transport.
