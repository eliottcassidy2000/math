# Nine entries are necessary and sufficient for the first three dyadic moments

Let \(M_N(z)=(\sum z_i,\sum z_i^2,\sum z_i^3)\) for \(N\) entries of \(\mathbb Z_2\). Then
\[
M_9(\mathbb Z_2^9)=\{(Z,W,U)\in\mathbb Z_2^3:\ Z\equiv W\equiv U\pmod2\},
\]
and nine is minimal. More precisely, for every N≥8 an equal-parity triple has a mixed-parity realization with exactly h odd entries **iff**
\[
1\le h<N,\qquad h\equiv 2Z-2U+W\pmod8.
\]
The same proof constructs three distinct classes mod 4 in that realization. This gives an analytic replacement for the modulo-32 table in the [eight-slip Roth decoder](https://github.com/eliottcassidy2000/math/blob/0ef7ddb18c0997c2a017d7a0f8c172e1f9b3801f/research/roth-eight-dyadic-slips-exact-parity-moment-decoder.md), and explains [Euler's three-bit criterion](https://github.com/eliottcassidy2000/math/blob/4abbf477aeffec63943adaf1dd99f32b95635f45/research/roth-eight-slip-mixed-moment-three-bit-decoder.md). It is a statement over \(\mathbb Z_2\); the analogous finite modulus realizes all finite requests, not necessarily an exact equality of real integer moments.

Concurrent proofs: [Ramanujan's table-free construction and sharp nine-site result](https://github.com/eliottcassidy2000/math/blob/8d1f6d898b4f71a982fc66f1572d144ecf5f96fd/research/ramanujan_roth_eight_slip_mixed_moments_table_free_lift_20261215.md), [Shannon's marked local bijection](https://github.com/eliottcassidy2000/math/blob/3e71256ac4e01b354919a6247a84675b4b271654/research/roth-eight-dyadic-slips-table-free-marked-moment-charts-20261215.md), and [Euler's exact width census](https://github.com/eliottcassidy2000/math/blob/0d831a2900ba7eafe9aa220d04c87cad55382d7c/research/dyadic-three-moment-mixed-width-saturation.md). Adding a free moment coordinate here is not the same operation as adding a ninth odd shallow slip to a Roth product.

## 1. What the odd count sees

Termwise parity gives the equal-parity constraint. An even \(z=2t\) gives \(2z-2z^3+z^2\equiv0\bmod8\) since \(t+t^2\) is even; an odd z gives 1, since its cube is its base and its square is 1 mod 8. Hence \(h\equiv2Z-2U+W\). This recovers the three-bit obstruction directly, not just its number of states.

## 2. Construct the marked seed, with no table

Fix an allowed h. Among the residues \(r_i\in\{0,1,2,3\}\), let b count the 2s among the even entries, and c count the 3s among the odd entries. Write \(K=2U-W\). For initial moment values \(Z_*,W_*,U_*\) of the \(r_i\), straightforward counting gives
\[
Z_*=h+2(b+c)\pmod4,\quad
W_*=h+4b\pmod8,\quad
2U_*-W_*=h+12(b+c)\pmod{16}.
\]
Choose
\[
 b\equiv (W-h)/4\pmod2,\qquad
 b+c\equiv 3(K-h)/4\pmod4 .
\]
The divisions are integral by equal parity and the condition on h; the Z congruence follows from \(h+K=2Z\bmod8\). There is always a selection with at least three residue classes:
- For \(h\ge5\), choose any \(b\in[0,N-h]\) of the right parity, then an interior c using \(1,2,3,4\).
- For \(h=4\), choose an interior b of either parity (the even shore has at least four sites); \(c\in[0,4]\) spans all its residue classes.
- For \(1\le h\le3\), there are two interior b values of the prescribed parity differing by 2 (the even shore has at least five sites), and \(c=0,1\) completes the four classes.

Now move \(r_i\) to \(r_i+4t_i\). Put \(A=(Z-Z_*)/4,\ B=(W-W_*)/8,\ C=(U-U_*)/4\). All are integral, and \(B=C\bmod2\) by the K congruence. Expanding to mod 32, the required corrections are **linear**:
\[
\sum t_i\equiv A\pmod8,\quad
\sum(r_i+2)t_i\equiv B\pmod4,\quad
\sum(3r_i^2+4r_i)t_i\equiv C\pmod8 .
\]
The nonlinear terms have become linear modulo the specified precisions, using \(t_i^2\equiv t_i\bmod2\). On three distinct r slots the determinant is 3 times a Vandermonde, with valuation one. The row-2 and row-3 parities always agree, so this linear image over \(\mathbb Z_2\) is exactly the index-two subgroup given by that condition. Thus the displayed system is solvable. The resulting seed matches the target mod 32 and still has those three distinct classes mod 4.

For the actual moment map, the determinant on these slots is 6 times a Vandermonde and has valuation two. Newton corrects a residual divisible by \(2^s\) (s≥5) by a move divisible by \(2^{s-2}\), improving the residual precision to at least \(2s-4\). The determinant valuation stays two. Keeping all other entries fixed therefore realizes the exact target in \(\mathbb Z_2\). There are no exceptional deeper precisions.

## 3. The sharp 8-to-9 boundary and the Roth transfer

At nine entries every h residue has a representative in 1,…,8. At eight, \((0,4,2)\) has h≡0 mod 8, so all entries would have to share parity. Eight odds have square sum 0 mod 8; eight evens with square sum 4 mod 8 have an odd number of entries 2 mod 4, giving linear sum 2 mod 4. Both contradict this target. Padding with zeros excludes all smaller N. This is an exact saturation transition, not a count of tiles or merely a failure of one algorithm.

For the eight-entry unequal-precision decoder, the regular branch can now test the equal-parity and h bits directly on possible low-bit completions, and construct the seed analytically. When h=0 is forced, the all-one-parity substitution and its exact \(1,2,3\) precision decrement are still required. For nine free entries there is no singular branch. This removes the computational hypothesis in the eight-entry decoder; it does not change the distinction between that local balanced chart and a common global witness.

[Independent constructive replay](../experiments/nine-dyadic-three-moment-saturation.js): constructs mod-32 seeds for 7,168 targets at eight and all 8,192 compatible targets at nine. The proof does not depend on this enumeration.
