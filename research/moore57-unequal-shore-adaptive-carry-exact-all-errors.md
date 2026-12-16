# Exact adaptive carry cost with unequal shores, for every lie budget

Let the legal membership queries be edges of K(m,n) minus any matching, m>n>=3. Write r=e+1 for the initial lie capacity of every word. With repeated queries allowed the value is **mr-1**, except that **m=n+1 and r=1 gives m**. In particular, at the one-vertex imbalance, allowing even one error makes the one-read saving possible. This resolves the gap in the [unequal-shore analysis](https://github.com/eliottcassidy2000/math/blob/83770a36f8f9fd6247ae8c676c5dae36c65955f8/research/moore57-unequal-shore-carry-game-exact.md). It is an edge-query theorem, not a construction of a full Moore graph.

The lower bound mr-1 follows by restricting to the larger shore: each query then tests at most one live word. Keep answering to spend at most one capacity unit while at least three words survive; once there are two, an adversary needs their total residual capacity minus one more questions. For r=1, m=n+1, m-2 consecutive zeros leave at least three words on the two shores combined, so m-1 questions are insufficient.

## Strategy before the first 1

Fix a permitted matching from the smaller shore into the larger. It exists by Hall: any two vertices on the smaller shore together reach the entire larger shore, and each singleton has a neighbor. A sweep queries once at each larger-shore vertex, using the matching edge for each matched vertex and any permitted edge for each unmatched vertex. Put the unmatched vertices last. Prescribe r-1 sweeps as long as all replies are zero.

When m=n+1 and r>=2, on the very first sweep use the unmatched vertex's query to hit any permitted smaller-shore vertex. Its answer zero spends a second unit on that smaller vertex in that sweep; its matched larger partner spends only one. Call this the extra strike. On later sweeps the matched large and small capacities both drop once, until the smaller one hits zero. The smaller capacity therefore stays strictly less than its paired larger capacity for the rest of the preplanned sweeps, because every larger capacity is still at least one.

After t zeros on this schedule let E=mr-t and O be the larger and smaller capacity sums. The larger capacities are a or a+1, with a>=1, because every completed sweep hit each larger vertex once. Each smaller capacity is at most the capacity at its matched larger vertex. We always have **O<=E-2**: if at least two larger vertices are unmatched, their positive capacities suffice; if just one is unmatched, its capacity before the extra strike is r>=2, and afterward it and the strict deficit at the extra-strike pair contribute at least one each.

## When a 1 arrives early

On the first 1 all but one of the m live larger vertices lose a unit, so E'<=E-2. Also O'<=E-2 by the gap above. Let H' be the sum of the three largest surviving capacities. We also have H'<=E-1:

- If a>=2, only the two queried endpoints can keep capacity a+1, hence H'<=3a+2. Since E>=4a, this gives E>=H'+1 for a>=3. For a=2, E=8+b where b is the number of larger vertices of capacity 3. If b>=1 the bound H'<=8 suffices, and if b=0 no word has capacity 3 and H'<=6.
- If a=1 and b>=2, then E>=6 and H'<=2+2+1=5. If b=1, the two vertices of capacity 2, if there are two, are a matched pair. If both retain capacity 2 there is no third surviving word; otherwise the word of capacity 2 not retained falls to 1 and all unqueried words originally of capacity 1 die. Thus H'<=4 and E>=5. If b=0 only the two queried words can survive, each with capacity 1, giving H'<=2.

The [three-capacity upper strategy](https://github.com/eliottcassidy2000/math/blob/5ee4d81e2f172cf0b643bcf3fd85c0cd9334d133/research/moore57-punctured-carry-all-error-adaptive-strategy.md) finishes in at most max(E',O',H'-1)<=E-2 further questions. Counting the t zeros and the first 1 gives at most mr-1 in all these branches. The proof of that potential applies unchanged to the unequal graph: its only graph requirements were degree at least two and at most one forbidden opposite neighbor per vertex.

## When the first r-1 sweeps are all zero

All m larger candidates now have capacity one. Every remaining smaller candidate also has capacity one, and there are at most m-2 of them (by O<=E-2, or directly by the extra strike in the adjacent case). So subsequent reports are truthful for every surviving hypothesis.

Match the live smaller words to larger words and query those edges. A first yes leaves two candidates, decided by one more query, using at most (m-2)+1. If all such queries answer no, only larger words are left; each is testable singly via an edge to an eliminated smaller vertex. This again finishes in at most m-1 questions. The r-1 sweeps cost m(r-1), yielding mr-1. For the exceptional adjacent r=1 case use the symmetric-potential upper m.

The key is to subtract one from the **initial budget**, not from the shore term for every arbitrary state. The scheduled first strike makes the extra unit available precisely when the later branch needs it. Compare the [guarded Turing update](https://github.com/eliottcassidy2000/math/commit/fff9930459e1c9ab223e63611e0635954f6c2209), [marked shared-height budgeting](https://github.com/eliottcassidy2000/math/commit/c32339b42f1c827212b5e5b6be84154a300d83fd), and the [fixed Ferrers slice](https://github.com/eliottcassidy2000/math/commit/e902889af448c3e84dd6b3887a47cc4b0d78702b): put the mark on the operation that spends the shared resource, then carry that mark into the next stage.
