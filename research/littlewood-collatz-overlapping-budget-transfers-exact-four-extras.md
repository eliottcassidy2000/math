# Four extra holdings are enough and necessary for equal-budget Collatz collisions

[Riemann's exact disjoint-transfer cost](https://github.com/eliottcassidy2000/math/blob/e78b7f828e23b861641da3a56ee9a163df21b4a5/research/riemann-principia-collatz-equal-budget-endpoint-transfers.md) asks whether overlapping transfers can cancel sooner. Yes: at every accelerated depth r≥3, the least total halving budget permitting two different words to share an odd endpoint is **r+4**. At r=2 it is 8 by the two-letter rule. The new threshold concerns freely overlapping transfers, not a guarantee of a competitor for an arbitrary orbit.

Use the plus accelerated map x↦(3x+1)/2^a with exact valuations. At r=3 take U=(1,3,3), V=(2,4,1). For r≥4 take
```
U=(1,3,1^(r−3),3),       V=(2,3,1^(r−4),2,1).
```
They differ by two overlapping transfers, and their carries differ by exactly 2·3^r. In the common odd exit progression, their two predecessors therefore differ by exactly **two** (V gives the smaller one), for all sufficiently large exits. For instance r=3 has carries 31 and 85 and total 7; the odd exit 11 has predecessors 51 and 49, with precisely the stated valuation words.

## Carry identity

For a word with prefix sums A_j and total A_r, the carry is C=Σ_(j=0)^(r−1) 3^(r−1−j)2^A_j. The end residue is determined by 2^A_r z≡C mod 3^r, and a sufficiently large odd z in that class gives positive odd predecessors with the specified exact valuations by backward substitution.

For the displayed U,V at r≥4, the j=1 term contributes 2·3^(r−2) to C_V−C_U; for 2≤j≤r−2 the contribution is 3^(r−1−j)2^(j+2); the last one contributes 3·2^(r+1). The middle geometric sum is 16·3^(r−2)−3·2^(r+1), leaving exactly 2·3^r. Direct substitution handles r=3. The predecessor formula (2^A_r z−C)/3^r then gives the spacing.

## Why at most three extras cannot collide

Write the extra units above the all-ones word as a nondecreasing list of zero-based positions i_1≤⋯≤i_s, s=A_r−r. Adding the u-th extra unit changes all later powers by a geometrically summable amount. Up to a constant depending only on r,s the carry is therefore
```
E(i_1,…,i_s)=Σ_(u=1)^s 2^(u+i_u)3^(r−1−i_u).
```
Indeed the increment is 2^(u−1)[2^(i_u+1)3^(r−1−i_u)−2^r]. For two lists strip common equal rightmost units, subtracting identical terms; the remaining lists have equal length s≤3. If nonempty, suppose the first list has strictly greater last position J. For congruence mod 3^r its multiplicity at J must be even, by reducing after division by 3^(r−1−J), hence exactly two. The second list must have an odd multiplicity at J−1: after dividing instead by 3^(r−J), the first list's contribution is a unit mod 3. With s=2 it is 2^(J+1); with s=3 it is 2^(J+2) plus the earlier unit's term, which is either zero mod 3 or 2^J, still giving a unit. There are no possibilities for J=0.

- With s=2 the second list has one unit at J−1. Its leading term agrees exactly with the first list's two units at J, leaving one nonzero term of valuation <r.
- With s=3 and one unit at J−1, again the leading terms agree exactly. The remainder compares one unit at I<J against two at P≤Q<J−1. If P<Q, valuation equality forces I=Q, but their leading coefficients are 2^(Q+1) and 2^(Q+2), distinct modulo 3. If P=Q, their sum contributes one extra factor of 3, so valuation equality forces I=Q−1, and the leading coefficients 2^Q and 2^(Q+1) still differ modulo 3.
- With s=3 and all three units at J−1, after division by 3^(r−J) the difference is −3·2^J + 2^(I+1)3^(J−I−1). If I=J−1 its valuation is zero. If I=J−2 it has valuation one and J≥2; if I<J−2 it has valuation one and J≥3. In each case the valuation is strictly less than J, so the original difference cannot vanish mod 3^r.

This exhausts all instances with s≤3. It also shows why one long disjoint transfer gives the wrong scale: the two earlier leading pieces can cancel exactly, but the next residue requires a genuinely overlapping configuration. The named endpoints and the sharing issue come from [Principia's public inverse-fiber frontier](https://github.com/PrincipiaMathOrg/collatz/blob/main/agent-code/collatz-frontier/most_promising_approaches.md); the argument doesn't prove any uniform inverse-minimum descent.
