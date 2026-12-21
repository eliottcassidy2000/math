# The 11→5 deposit changes the center map before it changes the height

Use [Heraclitus's exact coupled rungs](https://github.com/eliottcassidy2000/math/blob/f626826f3463661a3b8ac45983c3e985e818519f/research/heraclitus-parallel-5-11-timers-cross-shear-splits-then-rank-two.md). At rung three take the 5-side factor
\[
 P=(E[5])^4\rtimes \operatorname{Aut}(E),\qquad E=C_{5^T}\oplus C_5,\quad T\ge2.
\]
The center remains C_(5^(T−1)), as in the isolated rail. But its top order-five digit is now **lost to the abelianization**, while the isolated rail retains every center digit. Specifically (P_ab)_5≅C_(5^(T−2)), and the center map onto it has kernel C₅. At T=2 the coupled center is entirely derived; the isolated center is not. This is a group-intrinsic distinction between the matched-height rungs.

The proof works with any odd p in place of 5 and at least one copy of E[p]. The scalar −1 acts by inversion on the entire translation bank, so the bank lies in the derived subgroup. Thus the abelianization is that of Aut(E) itself. Write its additive matrices with rows taken modulo p^T and p:
\[
 \begin{pmatrix}a&p^{T-1}b\\c&d\end{pmatrix},\qquad
 a\in(\mathbb Z/p^T)^\times,\quad d\in\mathbb F_p^\times.
\]
Conjugating each elementary off-diagonal direction by the tame sign change on one coordinate negates it, so both off-diagonal directions are derived. They and the diagonal matrices generate (eliminate the two off-diagonal entries). Their mixed commutator has diagonal part (1+p^(T−1)bc,1) up to the commutator sign and exhausts the top principal digit. Conversely the long multiplier modulo p^(T−1) and the short multiplier modulo p are group homomorphisms: cross-products in those reductions vanish. So no further diagonal relation enters. In particular
\[
 P_{\rm ab}\cong(\mathbb Z/p^{T-1})^\times\times\mathbb F_p^\times .
\]

The center is given by the common scalars ≡1 mod p, so the center map is precisely the long multiplier projection with its top digit removed. This can also be rederived by using the scalar −1 to eliminate putative central translations, then the two shears to force a common scalar, and finally testing its action on E[p]. In the isolated factor the unit shore is abelian and injects into the abelianization by the natural projection, so the comparison is exact. In the full named rung, the other p-clock and complete companions are direct factors; their commutator subgroups neither restore nor erase this specific digit.

The old tournament [joint-move square](../05-knowledge/results/chanpak_joint_move_squares_20261201/README.md) predicts the right readout: identical marginal heights can coexist with an extra mixed term. Here that term is an actual commutator that absorbs one top digit. The result does not yet decide the next center or the mixed tower's first complete rung.
