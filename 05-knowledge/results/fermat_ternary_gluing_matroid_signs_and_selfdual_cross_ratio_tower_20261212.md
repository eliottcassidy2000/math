# What diagonal gluing data forget: ternary signs and an integral self-dual cross-ratio tower

December 12, 2026. Exact finite coefficient tests for the [diagonal projection dictionary](https://github.com/eliottcassidy2000/math/commit/6499f45facfeb7c7723c075a86868fb54310a45b), the [cross-ratio blindness](https://github.com/eliottcassidy2000/math/commit/84bf0d6333f64ec0eb80b65bc5adf0bc46eb2618), and the symmetric four-packet gluing. These are statements about coordinate codes, not all polarized elliptic quotients or analytic absolute shtukas.

## At precision one over F3: exactly a sign gauge

Let C be a labelled rank-k ternary code of length n. Its projection ranks give its labelled matroid. Choose a basis and normalize its generator to [I|X]. Let G be the bipartite support graph of X, with all n coordinate vertices (including isolates), and c its number of components. Among all labelled ternary codes with that same projection-rank table there are exactly 2^(n−c). They form one orbit under independent signs on coordinates. Specifying signs on a spanning forest of G determines the code; exactly n−c bits are necessary in the worst case. If one code is self-dual for the dot product, all the aliases are self-dual.

The equivalence part is the classical unique ternary representability of Brylawski and Lucas; compare [Seymour's GF(3) representation paper](https://www.sciencedirect.com/science/article/pii/0095895679900558). Here is the small matrix proof for this use. Basis-exchange minors detect the support. Every chordless support cycle has a square submatrix with exactly two nonzero determinant terms, each ±1. Their cancellation is decided by the matroid, since the submatrix determinant is the full basis minor obtained by the corresponding coordinate exchanges. Over F3, cancellation vs no cancellation determines their relative sign. Thus the product of the entrywise sign ratios of two representations around every chordless cycle is 1. Chords split cycles, so every cycle has product 1. Pick signs at vertices by following a spanning forest; they explain all edge ratios, exactly the row and column signs of X. Row signs of X are realized by signs on the basis coordinates and renormalization of I. The sign action fixes the code exactly when signs are constant on each connected component (compare the unique normalized X), giving the exact size and sharp read budget. These signs preserve the ordinary dot product.

## At every 3-power depth: even self-duality leaves an invisible digit per level

Over R=Z/3^a consider rank-two free direct summands of R^4, self-dual for the dot product, and reducing to the uniform rank-two matroid U_(2,4). The full answer is

    8 * 3^(a−1) labelled self-dual codes;
    3^(a−1) classes even modulo arbitrary coordinate unit scaling.

There are eight codes at each allowed labelled projective cross ratio t≡2 mod 3. Every subset projection has size 3^(a min(2,|subset|)), so all depth-a diagonal weight reports in the stated projection dictionary agree. Thus the missing higher digits are not just a lift of the first-layer signs.

Take the first two coordinates as a basis; the unique generator is [I|X]. Self-duality is XX^T=−I. Writing the first row as (u,v), both entries must be units because u²+v²=−1 modulo 3. The second row is s(−v,u), with s²=1, hence s=±1. Any unit u lifts an initial sign, and v²=−1−u² has exactly two unit solutions (the two signs mod 3 lift uniquely). This counts 8*3^(a−1). All entries and the determinant of X are units, proving the projection claim. Under arbitrary coordinate units, and no permutation of coordinate labels, the invariant

    t = X_11 X_22 / (X_12 X_21) = u²/(1+u²)

is complete: normalize any three of the four unit entries by row and column scales and the fourth is forced by the ratio. The map from u≡1 to t≡2 is bijective at each depth since its derivative 2u/(1+u²)^2 is a unit (or solve u²=t/(1−t) by Hensel). The two initial signs of u are the two lifts for each t; signs of v and s give the other factor four. The eight first-layer codes are exactly the four-triangle self-dual repair codes; the deeper statement is a coefficient-tower model, not an assertion that the original permutation lattice has higher conductor.

## General support test for diagonal probes

Suppose a systematic reduction [I|X0] over F_p is generic on its support: every square minor in X0 whose support permits a matching is nonzero. Consider arbitrary lifts X to Z/p^a with the same exact support and fixed reduction X0. Every corresponding square minor is either a unit (matchable) or identically zero (no matching). Therefore all coordinate projections of the row module [I|X] have identical Smith ranks and cardinalities at every subset. After quotienting by row and column units, there are exactly p^((a−1)β) distinct classes among these lifts, where β=|E(G)|−|V(G)|+c is the cycle rank. To see this, fix all spanning forest entries to chosen lifts by gauge units reducing to 1. All remaining β edges are free to lift independently and are unchanged under the residual gauge, which is componentwise constant with opposite scaling on the two sides. Enlarging to all unit gauges cannot identify two normal forms: preserving the forest requires the very same componentwise constraint. Thus at precision one a ternary cycle can transmit a sign through a zero/nonzero minor, whereas in a generic integral lift the same cycle carries higher unit data invisible to all the unchanged unit/zero minors.
