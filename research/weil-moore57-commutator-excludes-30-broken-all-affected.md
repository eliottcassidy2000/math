# Moore-57: the signed commutator excludes 30 broken seams touching every branch

Conditional on a degree-57 diameter-two Moore graph. Independently mark centered subspaces of the same dimension on its 57 leaf branches (56 slots each). A matching breaks when it fails to transport the marked subspace. If **every branch is affected**, there are at least **31 broken unordered matchings**. This holds for arbitrary equal-dimensional real subspaces, not just balanced halves or equal-block partitions. More generally, if there are at most 30 breaks and the common mark dimension is not a multiple of five, the affected count is **15, 20, or 30**, not 29 or 57. The known stronger bounds for binary halves are not replaced.

The methodological cue is the [octavic discussion's second gate on the same marked object](https://github.com/eliottcassidy2000/math/blob/d22b9626b41f0e9f9386dc578f49f5e25c37965a/research/octavic-denominator-primes-two-field-density-and-atomic-colors.md): keep the signed relation as well as its unsigned magnitude. Here [the prior clean-star test](https://github.com/eliottcassidy2000/math/blob/bf9f7c51663c0c8faa7ff72e69d99ac1a5927e7c/research/moore57-approximate-block-systems-29-broken-matchings.md) controls how many defects are needed locally; a signed commutator identity independently obstructs the global layout. The [previous equal-block floor of 30](https://github.com/eliottcassidy2000/math/blob/f445d0e535981a0070d40b0e17378ff9103376b5/research/heraclitus_moore57_equal_blocks_at_least_30_broken_matchings_20261216.md) excludes the 29-edge all-affected profile by a different argument. For the rooted matching formulation see [Stankovski Wagner](https://arxiv.org/abs/2610.04815).

## A transfer inequality for isolated broken pairs

Work on the sum of the slot-sum-zero contrast spaces. Let A be the self-adjoint leaf matching matrix and P the block diagonal orthogonal projector onto the markings. The Moore path law is A²+A=56I. For distinct branches, the direct and the 55 two-step routes give a pointwise partition of all 56 targets, hence sum to zero on contrasts. Put C=AP−PA and D=C*C=−C². The support of C is precisely the oriented broken seams, and the following equations are exact:
 
    AC+CA=−C,     AD=DA,     2 tr(AD)=−tr D.

The first follows by commuting A²+A with P; the second follows by multiplying twice by C. For the third, multiply AC+CA=−C by C and use cyclicity. In particular an unsigned defect cannot have all its trace on disconnected pairs, even though those seams may have nonzero local leakage.

Suppose all branches are affected. Write I for the vertices in isolated two-vertex components of the broken graph and J for all others, with e=|I| and h=|J|. Set Δ to the largest number of other vertices of J sharing a broken neighbor with a vertex of J. Thus each off-diagonal block row of D on J has at most Δ nonzero entries, and D has no off-diagonal blocks incident with I. Necessarily h>0 and Δ>0 by the trace law when C≠0. For e>0 set d=tr D_ii for any i∈I; it is positive and independent of i because AD=DA gives conjugacy by the full permutation A_ij for every distinct i,j∈I. Write S=∑(i∈J) tr D_ii. Positivity gives ||D_ik||_* ≤ (tr D_ii + tr D_kk)/2, by factoring the blocks as columns of C and applying the Frobenius Cauchy–Schwarz inequality. In particular the sum of the off-diagonal trace norms, with both orientations, is ≤ΔS. The signed trace then gives

    e d + S ≤ 2Δ S.                                           (1)

For i∈J, j∈I, take the block (i,j) of AD=DA, multiply on the right by A_ji and take its trace. The diagonal terms give d−tr D_ii, and the other terms sum tr(D_ik A_kj A_ji) for k∈J other than i. Sum over j∈I. For any such i,k the routes through I sum on contrasts to minus the h−1 remaining routes, counting the direct route. Their operator norm is at most h−1. Thus, after summing over i,

    |e S − e h d| ≤ (h−1) Δ S.                               (2)

Equations (1) and (2) give e S ≤ e h d +(h−1)ΔS ≤ [h(2Δ−1)+(h−1)Δ]S, so cancellation of S>0 gives the support-only constraint

    57 ≤ (3h−1) Δ.

When e=0 this last inequality is automatic, since h=57 and Δ≥1. No rank assumption or mark dimension enters this argument.

If there are at most 30 breaks and every vertex is affected, the total excess over broken degree one is k=2|E|−57≤3. A vertex in J is either of higher degree or adjacent to one, so h≤3k≤9. The number of vertices other than i sharing a broken neighbor with i is at most ∑(a adjacent to i)(deg(a)−1)≤k. If Δ≤2 the right-hand side of the support-only constraint is at most 52. If Δ=3 all excess is in the neighbors of a witnessing i; i itself is therefore degree one, and its single neighbor has degree four. All other vertices of that star have degree one and all remaining components are isolated pairs, so h=5 and the bound is only 42. Both cases contradict 57.

## A named two-route rank obstruction at 29 affected branches

Fix a branch j of broken degree s and let w=Cv for v supported in j. Then w is supported on its broken neighbors. If i is outside the affected set T, (AC+CA)_i=−C_i gives (Aw)_i=0. Put t=|T|. By triangle and Cauchy–Schwarz, the rectangular all-ones mask from s sources to t targets with its diagonal removed gives ||Aw||²≤[1+(t−2)s]||w||²: the scalar mask's Gram has diagonal t−1 and off-diagonal t−2. Likewise ⟨w,Aw⟩≤(s−1)||w||². This recovers (t−1)s≥56. At t=29 and with ≤30 seams some branch has s=2. Denote its two neighbors k,l. For any w≠0 both inequalities attain equality. The direct route gives A_kl w_l=w_k, and every two-step route through any i in T other than k,l carries w_l to w_k as well, by equality in the rowwise triangle bound. Every route through i outside T carries w_l to −w_k, since (Aw)_i=0. The plus and minus route sets are prescribed independently of v.

Fix a slot x in branch k. Pulling it back under those 56 direct/two-step routes exhausts the slots of l, so w_l at each slot is a prescribed sign times the single scalar w_k(x). This holds even when w=0. Hence C_lj has rank at most one, but A_jl C_lj is a nonzero difference of equal-rank orthogonal projectors and has trace zero. A nonzero self-adjoint rank-one operator cannot have trace zero. This excludes 29 affected branches at either 29 or 30 seams without treating the marks as sign lines.

If there were no breaks, trace zero on the 57 marked subspaces of dimension r would force 7 to have multiplicity 152r/5; so 5 not dividing r rules this out. For a common nontrivial equal-block partition, r=b−1 with b a proper nontrivial divisor of 56, so the condition holds. The short integer census with at most 30 breaks is:

~~~js
const candidates = [];
for (let t=2; t<=57; t++) {
  const s=Math.ceil(56/(t-1));
  if (s<t && t*s<=60) candidates.push(t);
}
if (String(candidates)!=="15,20,29,30,57") throw Error(candidates);
~~~

The 29 and 57 profiles are now absent in this general setting. No claim is made about realizability of 15, 20, or 30 affected branches.
