# Twenty points, twenty moves, and the signed descent from 27

## 1. The two twenties really are different

Use [11.a3 = X_1(11)](https://www.lmfdb.org/EllipticCurve/Q/11/a/3), E:y²+y=x³−x². Modulo 3 it has good reduction. There are five points over F3, so its Frobenius pi has characteristic polynomial X²+X+3. The Frobenius traces in degrees 1,2,3,4 are −1,−5,8,7, hence |E(F27)|=20 and |E(F81)|=75. Completing the square in characteristic 3 gives Y²=x³−x²+1; the separable cubic on the right has no root in F3, so its three roots are one Frobenius 3-cycle. They give the full C2² over F27. Together with the rational 5-line P this exhausts the twenty points:
    E(F27)=E[2] ⊕ <P> ≅ C2² × C5 ≅ C2 × C10.

Modulo five, X²+X+3=(X−1)(X−3). Choose Q on the second eigenline, so pi(P)=P and pi(Q)=3Q. It follows that pi³ fixes **all twenty rational states over F27** but acts by 2 on Q. Thus it is invisible as a permutation of the 20-point state space while still a nontrivial four-step clock on geometric 5-torsion. On the Q line, translation by Q and pi³ generate the nonabelian affine group F20; its relation is pi³ τ_Q pi^(-3)=τ_(2Q). Translation by Q does not preserve the F27 point set. By contrast translation by P commutes with pi³, so these two rational-looking operators cannot generate that F20. This sharpens the [previous torsion carry chart](../torsion_five_non_split_icosahedral_carry_20261206/README.md) rather than changing its sign convention. The geometric Q-line action is not the point-addition law on E(F27).

There is also a **rational-state** F20, using different move types: translation by P and multiplication by 7 (the latter is an isogeny, a permutation of this finite point set, not a degree-one curve automorphism). On C2²×C5 it fixes the two-torsion coordinate and acts affinely on the C5 coordinate, since 7≡2 mod 5 and 7≡1 mod 2. This has four orbits of size five. Point translations by the whole abelian group, on the other hand, act regularly on the twenty states. One can even make a regular F20 on those same states by choosing a four-cycle B of the four two-torsion addresses and using the move (T,s)→(B(T),2s) with a translation in s. The choice of B is extra structure, not Frobenius. Its square and order distinguish it from every point translation (the point group has no element of order four).

## 2. A common 100-site grid that separates the operations

For every r≥1, the ten-torsion over F_(3^r) is exactly
    E[10](F_(3^r)) ≅ C2^(2[3|r]) × C5^(1+[4|r]).
The indicators follow from the 3-cycle on the nonzero 2-torsion, and the order-four multiplier on Q. Thus within this setup E(F81) has full C5²; its remaining order-three component gives C5×C15. The first common full ten-torsion frame is over F_(3^12), with 100 sites (not all the curve's points there; the full point count is 532800).

On that grid, use triples (T,sP,tQ). Frobenius has cycle counts five each of lengths 1,3,4,12: each fixed P coordinate leaves one fixed T/t pair, one 3-cycle, one 4-cycle, and one 12-cycle. The F27 point group is the fixed set of pi³ (within this grid), and E[5] is the 25-site T=0 slice. Here a field restriction is literally a fixed-state condition for a labeled move, which is the metagraph distinction requested.

The moves can be isolated physically. The isogeny [7]pi^9 acts as multiplication by 2 on P alone in this grid; pi³ acts as multiplication by 2 on Q alone; pi^4 rotates only the nonzero 2-torsion. Together with translations by P,Q the induced permutation group is therefore C3 × F20 × F20. These statements use a choice of generators in the two eigenspaces and finite restrictions of field/curve maps, not an assertion that every map is defined over F27 or a curve automorphism. The finite-field replay builds F27 and F81 independently, counts points, verifies their group exponents and exhibits the Q eigenpoints.

## 3. Where 5→7 and 27 really meet, twice

The [level-11 newform](https://www.lmfdb.org/ModularForm/GL2/Q/holomorphic/11/2/a/a/) has a_3=−1. The good-prime Hecke rule gives a_27=a_3³−2·3a_3=5. The extension trace is instead a_3³−3·3a_3=8. Consequently the **deficit from 27 itself** is
    27−#E(F27)=8−1=7=a_27−3a_3−1.
This is an exact 5-to-7 bridge within the level-11 calculation: introducing the extra trace product and then subtracting the point-count offset. It is not equality of the newform coefficient and the Frobenius trace. The earlier [level-11 Frobenius note](../micro_macro_descent_atlas_20261205/LEVEL-11-FROBENIUS-AND-THE-FIFTY-FIVE-TOWER.md) gave the distinct readings at 3,7,11 and a nested sevenfold tournament family.

On the positive minus-Collatz sheet (conjugate by negation to ordinary Collatz on the negatives), the [known odd cycle](https://web.williams.edu/Mathematics/sjmiller/public_html/372Fa15/addcomments/Lagarias_3x%2B1AndItsGeneralizations.pdf) 5→7→5 is much more literal:
    5→14→7→20→10→5,        27→80→40→20→10→5.
The second route joins the first at 20. It is not the famously long 27 trajectory of the positive plus sheet. Also 20 is the exact aliquot input from the [prior reflection note](../aliquot_reflection_six_golden_rails_20261206/README.md): s(20)=1+2+4+5+10=22=2·11 and 2·20−s(20)=18. The arrow 20→22 in the aliquot graph and 20→10 in the minus-Collatz graph have the same source and different rules.

There is an infinite exact version of the 27 tail. All positive odd immediate predecessors of 5 under the odd-only minus map are n_k=(5·4^k+1)/3, k≥1: 7,27,107,427,… . Indeed 3n−1=5·2^a forces even a modulo 3; the zero exponent gives an even source and is discarded. The n_k satisfy n_(k+1)=4n_k−1, and their unaccelerated paths enter the same tail at 20. This is a proved family of returns, not a basin classification or a relation between Frobenius and Collatz as maps.

The operative lesson is to store separately **state count, move group, fixed set, and clock period**. The exact obstruction is pi³: trivial on the 20 states, visibly nontrivial on the other 5-torsion line. No count-only metagraph can recover that distinction.
