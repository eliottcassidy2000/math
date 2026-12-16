# Mixed Petersen face-pool errors: the complete fixed-budget phase diagram

Let s shared cut faults each flip both reports from the same face cut when both representatives were used, and let t individual report faults flip one report each, per hypothesis. Both complementary face subsets are available once. The task is fixed-bank zero versus two breaks on the projective Petersen map. Put m=s+t and q=2s+t.

- With s=0 use the [independent complementary-report table](https://github.com/eliottcassidy2000/math/blob/5ad92d280aed9dc61c8c4b302714ee29125bdcc0/research/petersen-face-pools-all-fixed-fault-budgets.md#if-complements-count-as-separate-reports).
- **With s≥1 and m≤7, the optimum is exactly the once-only budget at m:** 7, 11, 14, 20, 23, 27, 30 for m=1,…,7. In this entire regime complements never help. For instance (s,t)=(1,5) requires 27 reports, rather than the 29 of the independent-weight upper bound at q=7.
- With m≥8, use [Littlewood's effective-budget law](https://github.com/eliottcassidy2000/math/blob/0a674dbdbbc8acaeb0d19f8deb9d998b6ab878f4/research/littlewood-petersen-face-pools-correlated-and-independent-faults.md): at q=8,…,15 the exact costs are 35,38,42,45,51,54,58,61; q≥16 is impossible.

Thus (s,t)=(1,6) costs 30, but (1,7) costs 38. The switch is not an artifact of the starting bank.

## Proof of the low-total regime

For a rival, let j distinct queried forms see it, k of those doubled. Between the two hypotheses the adversary can cancel up to 2s forms, then 2t individual bits. As in Littlewood's proof, the residual after the cut step is max(0, j−2s, j+k−4s). This expresses the two different ways a rival can be protected:
```
j >= 2m+1  OR  j+k >= 2q+1.
```
Conversely if neither condition holds, the opposite truth words have intersecting mixed-fault balls, by deleting doubled forms first and partitioning both types of deletions between the hypotheses. In particular any working bank has ordinary minimum rival distance at least 2m+1. With a once-only bank k=0 and the first branch alone decides, giving the stated upper bounds. For m≤3 the independent-report lower bound at m already matches them.

For 4≤m≤7, every bank has rank four or five, since its only possible nonzero kernel vector is the omitted all-six syndrome u. Rank five implies a form that reads 1 on u. Restrict to its zero hyperplane and drop that physical coordinate. Every nonzero vector remaining is tested. Using the elementary dimension-four distance bound G(d)=d+ceil(d/2)+ceil(d/4)+ceil(d/8) gives n≥1+G(2m+1), exactly 20,23,27,30.

Rank four instead forces every form to kill u. Thus only 15 nonzero forms are available, exactly eight of which see each given rival. In particular j≤8, so for m≥4 the first branch is impossible on every rival. Rank four would therefore require ordinary minimum distance 2q+1, giving n≥G(2q+1). Since s≥1, we have q≥m+1 and G(2q+1)≥G(2m+1)+2. This is strictly more expensive than the claimed optimum, so a rank-four bank cannot provide a shortcut. In fact if q≥8 it cannot work at all, since even two copies of the eight active forms give only 16 ones.

There is no change of geometry or hidden independence assumption here. The low-total regime is priced by distinct cuts; the high-total regime is priced by total physical errors. Neither law applies to adaptive reads, to literal edge queries, or to recovery of the missing antipodal bit.
