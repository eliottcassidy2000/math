# A second arithmetic square gate for the integral name-symmetry group

2026-12-23. Riemann's v=7 example has maximal rank128 rational bank of 17 planes, with integral name symmetry A17, whereas binary rank128 has an 18-plane bank. The [complete rational capacity theorem](https://github.com/eliottcassidy2000/math/commit/dcecc2a361cb59f0858e13ddffa2d887393119bf) now supplies infinitely many other even-generator split simple cases. The obstruction to odd *name symmetry* is distinct from the capacity gate.

Let k≥6 be even, let n=2^(k/2), and suppose the rational Clifford algebra of the negative Gram 2I+J on k generators is split Mat_n(Q). In a minimal irreducible realization take any integral lattice L stable under the equianharmonic T_i=(I+X_i)/2, with X_i²=−3, X_iX_j+X_jX_i=−2. There are N=k+3 named planes. The following statements concern this split minimal even case.

## 1. Necessary and sufficient gate for some full-name lattice

The even permutation subgroup always lifts integrally, with named kernel ±I. Indeed double transpositions suffice to generate A_N; normalize their names to (infinity,0) and two slopes a,b, and use the integral involutive-projective lift (x,y)↦(w^-1 y,−w x), w=a−b, w²=−I. By the equianharmonic relations it exchanges those two pairs, fixes every other named plane and squares to −I. The full named subgroup acts diagonally by a common centralizer of all T_i; since they generate Mat_n(Q), it consists of rational scalars. Its intersection with GL(L) is exactly ±I. Thus the even subgroup is a nonsplit double cover of A_N.

Write c=(k+2)/2. Let V denote the rational oriented Clifford volume for the k-generator Gram, normalized to have square

    V² = (−1)^(k(k+1)/2) det(2I+J)
       = (−1)^(k/2) 2^k c.

For k even it anticommutes with every X_i. A=(X_i−X_j)/2 has square−I and conjugation by A realizes minus the orthogonal reflection exchanging these two generators. Thus P=VA conjugates the exact named slopes by the transposition (i,j), while preserving 0,∞,I. It satisfies P²=V². Every other rational lift of the same transposition differs by a rational scalar: this follows by taking the ratio and invoking the matrix centralizer. Consequently an integral unimodular lift would have its square a scalar unit ±1, which is possible only if c is a rational square, equivalently an integer square. If c is nonsquare, every stable integral lattice has exactly the even-name group.

Conversely if c=s², P0=P/(2^(k/2)s) is rational, permutes T_i and squares to (−1)^(k/2)I. Enlarge any common stable lattice to L'=L+P0 L. Because P0 normalizes the generator order, L' is still stable under every T_i. Because P0²=±I, P0 preserves L' and is unimodular on it. All even name lifts also preserve L': each is expressed using integral combinations of unit slopes and their differences in this new lattice. Therefore some integral realization has the full S_N name action, with kernel ±I. It is a nonsplit central double cover of S_N, since its double-transposition lifts square−I.

For this symmetrized lattice, a transposition lift has square +I when k≡0 mod4, −I when k≡2 mod4; the latter transposition has order four. The square is invariant under changing the sign of a normalized lift. No claim is made here that every original stable lattice admits the full group when c is square; L' is an explicit common-lattice repair.

## 2. Consequences at maximal integral capacity

From the established capacity formula, for v=v2(n) and minimal plane size n=2^v:

* If v≡0 mod4 and v+1 is a sum of two squares, the maximal bank has k=2v, N=2v+3. The extra symmetry gate is v+1 being a **square**, stronger than being a sum of two squares. At v=4 (n=16, N=11), c=5 is not square: every stable minimal rational lattice has only A11 name symmetry, even though the binary 11-plane bank has an S11 name action. At v=8 (n=256,N=19), c=9 is square: the full S19 name action lifts on the symmetrized integral lattice, with transpositions of order2 in its double cover.
* If v≡3 mod4 and 2v+3 is nonsquare, then k=2v is the maximal integral bank, N=2v+3. Here full name symmetry is possible exactly when v+1 is square. v=7 gives N=17 and c=8, Riemann's A17 case. v=15 gives N=33 and c=16: although 33 is not square and the next leg is absent, all 33 names can be permuted integrally on a symmetrized lattice. The odd transposition lifts have order4.
* At k=6 (n=8,N=9) the split even subbank has c=4, so it can have full 2.S9 symmetry of the order-four transposition type; this does not contradict the ten-plane odd-generator bank's 2.A10 group, because the symmetrization need not preserve a chosen tenth plane.

Thus arithmetic capacity and integral name-symmetry are genuinely different gates. For example v=15 admits full name symmetry at the maximal 33-plane bank despite failing the odd-center square gate for plane34. The two independent scalars here are v+1 and 2v+3, exactly a distinction the earlier odd-square theorem warns not to collapse.

Three archive roots: [Bott doubling and Petersen spin](../05-knowledge/results/fermat_bott_doubling_gaussian_petersen_spin_20261209.md), [odd-square inverse and coprime parameters](../05-knowledge/results/odd_square_20260921_inverse.md), [Clifford chiral fibres](kaczynski-clifford-chiral-fibers-fixed-support-moore-graph-mondrian.md). Here the actual Clifford volume, not a sign analogy, sets the global determinant-normalization barrier. This is a partial symmetry classification for split minimal even generators; nonsplit and nonsymmetric lattices remain separate, and no absolute shtuka is constructed.
