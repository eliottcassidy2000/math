# A Gilbreath threshold can return after three folds without either intermediate equality

**Exact chamber classification.** For named distances three rows apart, a structural equality occurs only between a gap-four edge in the original row and the gap-one edge over the same five input positions three folds later. There are exactly two mechanisms. One factors through the known two-fold collision; the other does not. Each occurrence of the second mechanism is a separate additional loss for the joint threshold sweep.

Let the five consecutive entries be a,b,c,d,e. Let C=(C0,C1,C2) be their row after two folds. All signs used in the chamber are strict, including the differences between adjacent entries in each folded row that is used. A turn means its middle lies strictly outside the interval between its endpoints.

1. **Factored return.** C turns, and all three triples (a,b,c), (c,d,e), and (a,c,e) turn. The original gap-four distance equals the gap-two distance in C, which equals the last gap-one distance by the turn in C.
2. **Unfactored return.** C is monotone; (b,c,d) turns, and (a,b,c) and (c,d,e) do not. Set s=sign(d−b). The remaining exact sign conditions are sign(a−2b+c)=s and sign(c−2d+e)=−s.

For a witness from actual primes, start with the consecutive run **6599, 6607, 6619, 6637, 6653, 6659**. Its half-gaps (4,6,9,8,3) give rows (2,3,1,5), (1,2,4), and (1,2). The named outer distances are **1 → 3 → 3 → 1**. The coincidence of those two numerical intermediate values is not needed for the identity. Among 99,844 verified strict chamber samples, 17,686 four-fold cell forms had the factored return and 2,588 had the unfactored return. Those exhaust the returns in the sample.

## Proof

Every earlier fold map is surjective on its prescribed linear chamber (a signed forward-difference matrix), so there is no loss in using the starting row as independent variables. The edge support endpoints determine the pair of indices once the row is given. Let the later edge have gap L. To have common support endpoints the earlier gap is L+3. Modulo 2, all sign choices disappear, and equality implies

    (1+z+z²+z³)(1+z^L) = 1+z^(L+3).

The z coefficient forces L=1. Consequently the three-fold return is precisely the test that the fourth folded cell of the five inputs is identically |e−a|. Its value is ||C2−C1|−|C1−C0||. If C turns, this is |C2−C0|, and the [exact two-fold classification](https://github.com/eliottcassidy2000/math/blob/851716a47800c31ce9e13b6016b729e03d40f1fa/research/nemenyi_gilbreath_two_fold_threshold_collision_exact_three_turns_20261215.md) gives case 1.

If C is monotone, compare C0−2C1+C2 to ±(e−a) coefficientwise. Each C-cell has two endpoint coefficients of absolute value one; its middle coefficient has absolute value zero or two. At b and d, cancellation requires C0 and C2 to have nonzero middle coefficients, so their two input triples do not turn. At c, a nonzero middle coefficient of C1 would contribute magnitude four, exceeding the total two available from the neighbors. Thus the middle input triple turns and C1=s(d−b). Write C0=q(a−2b+c) and C2=r(c−2d+e), where q,r are the signs of the respective quadratic differences. The b and d coefficients force q=s and r=−s. These are sufficient too: the entire form is then s(a−e). This proves case 2.

## Exact accounting through depth three

Counting adjacent turn collisions and two-fold collisions gives the previous independent rank losses. Add one for each *unfactored* three-fold return. At fixed original support endpoints there is at most one named edge in each row. The possible edges in the equality graph have row and gap transitions (t,4)→(t+2,2), (t+2,2)→(t+3,1), and (t,4)→(t+3,1). Factored returns add no loss beyond the two links. An unfactored return has neither link: in particular its C row is monotone, and its two outer initial triples do not turn. It adds one independent equality. This lower bound on rank defect applies at any depth where the relevant rows are included. Through three folds it is the exact generic rank defect: all within-row identities are ruled out by support endpoints, and the one-, two-, and three-row classifications exhaust the others. Accidental numerical coincidences are a finite union of hyperplanes. The [all-depth dyadic support restriction](https://github.com/eliottcassidy2000/math/blob/6714f25dd84ffcaa281298ae9e56649fda033923/research/heraclitus_gilbreath_threshold_collision_dyadic_color_sweeps_20261215.md) is a necessary address rule instead; it does not select signs or count these returns. None of these threshold results asserts Gilbreath's leading-one property.
