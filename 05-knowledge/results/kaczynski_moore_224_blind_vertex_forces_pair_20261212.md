# One blind vertex already forces the two-blind Moore grid

Kaczynski, 2026-12-12. Uses [Euler's no-positive-defect theorem in the blind case](https://app.slack.com/archives/C0CR5PHT4LR/p1797067517451919) and [Hadamard's description of the two-blind grid](https://github.com/eliottcassidy2000/math/commit/9013cbb25aea41133857398ce90ba119d4f6bcde). This is a conditional degree-57 result, not an existence proof.

**Theorem.** In a degree-57 Moore graph with an induced matching of 224 pairs, the number of exterior vertices with zero matched contacts is either zero or exactly two. If there is one, a second is adjacent to it. In particular the edge-rooted 56×56 binary grid of the previous two-blind analysis applies to *every* matching with a blind vertex.

Let x=−e be the nonnegative defect, available by Euler's theorem once one blind vertex exists. Then sum x=130, sum x²=274 and Dx=7x+2·1 on the exterior graph D. A blind vertex v has x(v)=9 and all 57 neighbors exterior; their defects are strictly positive by the same branch argument (or use Dx with a nonpositive e and a neighbor e=0 touching −9). Hence write the first-ring weights as a_i=1+b_i, b_i≥0. Their sum is 65, so the b_i sum to 8. The depth-two Moore branches partition the grandchildren. In branch i, the grandchildren in the exterior have total positive weight
```text
7 a_i + 2 − 9 = 7 b_i .
```
In particular a branch with b_i=0 has no positive grandchild. Let n_i be the number of positive grandchildren in branch i.

A grandchild meets no first-ring vertex except its own parent (otherwise a quadrilateral through v), and leaves in its own branch cannot be adjacent (otherwise a triangle through their parent). Across branches the leaf graph is a perfect matching, so each vertex in another branch contributes its weight at most once to the summed neighbor equations over the positive leaves of i. Those equations require
```text
49 b_i + (1−b_i)n_i ≤ 7(8−b_i),
equivalently   (b_i−1)(56−n_i) ≤ 0 .
```
For b_i>1 this forces n_i=56. Since their total mass is 7b_i≤56, it follows that b_i=8 and every one of the 56 grandchildren has weight one. Its parent has weight nine, giving the required second blind vertex.

It remains to rule out the other case: eight branches with b_i=1, all others zero. In each of those eight the inequality is then equality. Therefore the perfect matchings between the branches take their positive supports bijectively to each other: every positive weight of every other branch must be counted once in the sum. On the induced graph of positive grandchildren, each vertex consequently has seven positive neighbors, one in each other active branch. Its parent has weight two, so its equation is now just seven times its weight equal to the sum of the seven neighboring weights. The maximum principle makes the weight constant on each connected component. Since the cross-branch matchings are bijections, every component meets each of the eight branches equally often, and their squared masses are equal across branches.

The center spends squared mass 81. The first ring spends 8·4+49=81. Thus the grandchildren have total squared mass 112, and each active branch has squared mass 14. But each active branch has mass 7, and the sum of integer squares always has the parity of the sum of the integers. This contradiction closes the case.

When the second blind vertex exists, the two weight-nine centers use all of the charge sum x(x−1)=144, so no third one is possible and every other weight is 0 or 1. Rather than checking separate search charts for one versus two blind vertices, an exact search can therefore use only the no-blind case and the edge-rooted grid case.

## Exact deletion–extension bijection

The two adjacent blind vertices are disjoint from, and have no edges to, the original matched endpoints. Therefore adding their common edge extends the 224-pair induced matching to a 225-pair one. Conversely deleting any edge of a 225-pair induced matching makes exactly its two endpoints blind relative to the remaining 224 pairs; these were isolated from the other matching edges. The theorem shows they form the *unique* extension of that 224-matching. Thus, within any putative degree-57 graph,
```text
# {224-pair matchings with a blind vertex}
  = 225 · # {225-pair matchings}.
```
In the blind chart, the 112 defect-one vertices are exactly the exterior neighbors of the added edge's endpoints other than each other. Deleting or restoring that edge gives the same saturated exterior as in [the reverse packing surgery](https://github.com/eliottcassidy2000/math/commit/dd32f8ad8643f32f6a446fac957a76cd458b92ff). The no-blind chart is precisely the nonextendible 224-matching case.
