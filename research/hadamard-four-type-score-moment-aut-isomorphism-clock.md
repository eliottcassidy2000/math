# Two global score moments recover the whole four-type carpet, including converse

2026-12-23. Extends the [binary similarity hierarchy](https://github.com/eliottcassidy2000/math/commit/3878e66dcfac2d05341e00d3ff19578e86916acb) and [integral characteristic-polynomial precision](https://github.com/eliottcassidy2000/math/commit/e1274aa6ddcc7a2575c67dcf3f5f94eb9c1cec9a). The full graph isomorphism problem of this lex family is simpler still: two exact scalar score moments suffice, and automorphism group size has an independent base-four readout.

Let W=T_(r-1)[...T_0] where T_i is one of the 4 isomorphism classes on four vertices, index0 innermost. Choose a vertex uniformly among all N=4^r. Its outdegree D=sum_i 4^i D_i, with D_i independent and uniform among the four scores of T_i. This is the literal base-four decomposition: each higher arc contribution contains one entire inner copy; the low part is the chosen local score. The score multisets are
```
transitive : (0,1,2,3)
source chiral : (1,1,1,3)
sink chiral : (0,2,2,2)
strong : (1,1,2,2)
```
All means are 3/2. The fourfold variances are respectively 5,3,3,1; the four-thirds third central moments are respectively 0,+1,-1,0.

## A 2-moment exact isomorphism decoder

With mu=(N-1)/2, put V=4 E[(D-mu)^2], S=(4/3)E[(D-mu)^3]. Independence and zero centered means give
```
V = sum_i 16^i v_i, v_i in {5,3,1},
S = sum_i 64^i s_i, s_i in {0,1,-1}.
```
Ordinary base16 digits recover every type ignoring chiral converse. The signed base64 expansion is unique: for a first differing low digit, the difference is in {-2,-1,1,2}, nonzero modulo64, so inductively recover all digits. At every chiral position the sign decides the converse. Consequently no two different four-type words are graph-isomorphic. Precisely 4^r isomorphism types occur in the lex family, 2^r of them self-converse (only transitive and strong factors), and (4^r-2^r)/2 converse pairs. Converse acts by S->-S. V alone reads 3^r types; S fills exactly the chiral bits. This does not claim the family exhausts A000568.

For comparison, the single triangle coefficient of the characteristic polynomial is also an exact three-type integer decoder without fixing a common suffix:
```
#directed triangles in W = 4^(r-1) sum_i 16^i a_i,
a_i = 0,1,1,2 respectively.
```
Proof: a directed triangle either lies within one block or uses three distinct blocks (two vertices in the same block cannot make a directed cycle with a third), giving count 4 c(U)+a(T)|U|³. This is the same base16 information as V, since v_i=5-2a_i. The previous 2-adic characteristic coefficient theorem is stronger at *lower precision* than this one coefficient: above a fixed first-chiral suffix of length k+1, the full polynomial sees the first differing outer type 6k+3 bits earlier than the triangle coefficient does.

## Automorphism clock

For any tournament U, write A=Aut(U), g=|A|. The four outer types have
```
Aut(transitive[U]) = A^4
Aut(source chiral[U]) = Aut(sink chiral[U]) = A × (A^3 semidirect C3)
Aut(strong[U]) = A^4.
```
Here group isomorphism, with the indicated C3 cyclically permuting its three factors. Proof: the transitive factor concatenates four copies, and every tournament has a unique ordered decomposition into strongly connected components. Automorphisms fix the components separately, so concatenation multiplies their automorphism groups. A chiral factor concatenates one U and a C3[U,U,U] block. The latter is strongly connected and its three shores are its maximal proper modules: a module meeting two shores must contain every vertex in the third shore (which distinguishes the first two), and then every vertex in all shores, by cyclic orientation. Thus every automorphism permutes the three shores by a cyclic rotation and acts within them independently. The strong four-point tournament is C3[T2,1,1], where T2 is the 2-vertex transitive tournament. Hence strong[U]=C3[U+U,U,U] has the same three maximal proper modules, of sizes 2|U|, |U|, |U|. No nontrivial cyclic rotation fixes that size pattern, and the doubled shore automorphism group is A². This proves the formulas even when U is not strongly connected.

Therefore log_3 |Aut(W)| = sum_i 4^(r-1-i) c_i where c_i=1 at a chiral letter and 0 otherwise. This is an exact ternary-size / base-four position clock. Both chiralities contribute the same group size; both nonchiral types contribute no new symmetry. The 2^r self-converse words thus have trivial automorphism group. Summing orbit sizes over this family, the number of *labeled* N-vertex tournaments is
```
N! product_(j=0)^(r-1) (2+2 * 3^(-4^j)).
```
This graph isomorphism theorem is independent of binary matrix similarity, whose much smaller hierarchy need not preserve even the chiral position clock.

Roots:
- [Weil rational composition](https://github.com/eliottcassidy2000/math/blob/main/research/weil-crypto-018-tournament-lex-characteristic-rational-composition.md), lower-degree characteristic coefficient.
- [Neményi Artin–Schreier resonance](https://github.com/eliottcassidy2000/math/blob/main/research/nemenyi-cyclic-shadow-lift-artin-schreier-resonance.md), contrast between fixed binary spectrum and actual marked integer lift.
- [Nine-clock self-converse isomorphism census](https://github.com/eliottcassidy2000/math/commit/d9e19eb54e45c4adc35237f44c613127a0071655), where one must separately prove graph isomorphism, not just similarity.
- [Modular margins / common phase](https://github.com/eliottcassidy2000/abstract-structures/commit/2a2bb096de741a012efaaa25d3106eae7656eea1) named score gluing provides the physical radial digit rather than a generic arithmetic coin.

Finite lex result only. The user's full A000568 sequence, Chan–Pak and absolute shtuka remain open.
