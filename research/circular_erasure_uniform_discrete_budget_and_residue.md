# A uniform maximum-product law for circular pure erasures

Let (F_k(r,D)) be the worst-case optimal number of circular-interval reports to distinguish the two verdicts on (2r) alternating runs, using at most (k) feedback batches and tolerating (D-1) marked erasures (no lies). The [balanced-arc recurrence](https://github.com/eliottcassidy2000/each-problem/commit/a9e59e73c2c29e8e3de48f4a85589cfc2cf2086f) is exact. The [previous maximum-product formula](https://github.com/eliottcassidy2000/each-problem/blob/ce21cfde6c02a45d7527c0f0959fd3840e6075f4/gilbreath/circular-erasure-uniform-and-fixed-budget-asymptotics.md) identified the leading coefficient with (D) fixed. One can instead keep its error proportional to (D) uniformly over *all* (r,D).

For fixed (k), set (S=D+k-1=ka+b), (0le b<k), (P_k(D)=a^{k-b}(a+1)^b), and (c=2^{-(k-1)/k}). Then
[
 F_k(r,D)= k c, (rP_k(D))^{1/k}+O_k(D)
 qquad (r,Dge1).
]
The constant is independent of both (r) and (D).

## Proof via nested demand thresholds

Use (F_k(0,d)=0) and (A_k(d)=kcP_k(d)^{1/k}). The case (k=1) is (F_1=rD). Put (eta=1/(k-1)) and suppose the result at (k-1).

Consider an integer opening (tge D), so its all-erased branch is impossible. To leave *at least* distance (d), (1le dle D), the arc parameter must satisfy (tell/r<m=D-d+1). Because (tge D), this already imposes (ell<r). The largest possible descendant order is
[
 q_d=leftlfloorrac{lceil rm/tceil}{2}ightfloor,
 qquad |q_d-rm/(2t)|le	frac12.
]
This counts positive odd integers strictly below (rm/t); even lengths are dominated by the preceding odd length. The exact tail is (max_d F_{k-1}(q_d,d)), including the zero-order convention. Indeed, every such largest arc has residual distance at least (d); conversely every arc of exact distance (d) lies in the corresponding nested threshold. No assumption about a nonempty *exact* budget bin is needed.

Induction, (A_{k-1}(d)le d+k-2le(k-1)d), and the Hölder inequality (|u^eta-v^eta|le|u-v|^eta) give
[
 t+max_d F_{k-1}(q_d,d)
 = t+left(rac r{2t}ight)^eta
       max_{1le dle D} m^eta A_{k-1}(d) + O_k(D).
]
The error is uniform over all such openings; it is not accumulated across all bins. The real minimum of the displayed leading envelope is (A_k(D)r^{1/k}), at (t_*=A_k(D)r^{1/k}/k), by differentiation and the maximum-product recursion (P_k(D)=max_d(D-d+1)P_{k-1}(d)). The positive factors in that recursion sum to (D+k-1), so balancing them proves the formula for (P_k). As (P_k(D)^{1/k}ge D/k), for all sufficiently large (r) in terms of (k), (t_*ge D). Round (t_*) up: its cost goes up by at most one before the (O_k(D)) error, because the continuous tail decreases. The rounded opening is admissible for these (r) since (A_k(D)le D+k-1).

For the lower bound, any opening (t<D) leaves an odd arc of length parameter (ell<r/2) within 2 of (r/2) with at least (D/2) distance left, including (t=0). Its child order is (r/4+O(1)). Induction and (A_{k-1}(d)ge 2^{-(k-2)/(k-1)}d) give a lower bound (gg_k D r^{1/(k-1)}) for sufficiently large (r), uniformly in (D). This exceeds (A_k(D)r^{1/k}) once (r) is large enough. The remaining bounded range of (r) follows from (0le F_kle rD), with (O_k(D)) error.

## The residue correction when the orders grow faster than budgets

Write (R=r^{1/k}), (ho=b/k). As (D	oinfty), Taylor expansion of the logs of the (k) balanced factors gives
[
 F_k(r,D)=cRleft[S-rac{k^2ho(1-ho)}{2S}ight]+O_k(D+R/D^2).
]
The factors have mean (S/k), offsets (-ho) and (1-ho), and mean squared offset (ho(1-ho)), giving the displayed sign and constant. Thus if (D^2=o(R)) the residue correction is resolved on its natural (R/D) scale; it vanishes for (kmid S). If (D=o(R)), the first correction to (cDR) is (c(k-1)R+o(R)) for growing (D). This is complementary to the [large-budget correction (D/(2k))](https://github.com/eliottcassidy2000/math/blob/6aecd4ed3746740492eb8b233ba9cbf7ed4e3e16/research/ramanujan_circular_erasure_feedback_second_order_and_uniform_rounding.md), which describes the opposite regime (R=o(D)). Neither statement computes the crossover at (Dasymp R).

This is a pure-erasure observer result, not a prime-gap or mixed-lie theorem.
