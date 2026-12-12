# The invisible quartet embeds its full product metric in the arc-flip metagraph

**Proved.** Let T(w) be the strong wrapper around an ordered word of the [four seven-vertex indexed twins](https://github.com/eliottcassidy2000/math/commit/b947fe2b3a4bfa50bc338f581e9d2f20c5c62f25). Use the convention that later slots beat earlier slots, and wrap their core J by J→u→v→J. For every two words of length k,
```
dist(T(w),T(w')) = sum_i dist(w_i,w'_i),
```
where each local distance is the minimum number of arc disagreements after relabeling that seven-vertex slot. Every optimal relabeling preserves all slots and both wrapper vertices. Every shortest path therefore stays in the **slotwise** arc-flip product; it can leave the four-letter family, unlike [Hardy's five-vertex binary cube](https://github.com/eliottcassidy2000/math/commit/2e43bb3ce6dbf56eb04157ba020c548c9b101e58), because some local distances exceed one.

The proof in fact uses only that all seeds have order seven, all internal outdegrees are between 2 and 5, and all local pair distances are at most 3. Neither equality of the exact sorted scores nor the common indexed law is needed for the metric. In the four-letter example the local matrix is
```
0 2 2 3
2 0 2 2
2 2 0 1
3 2 1 0
```
so the result describes an isometric 4^k-point metric fiber, with diameter 3k, in the full metagraph.

## 1. Price one-end disagreements separately

The unlabeled arc-flip distance is the minimum Hamming disagreement over vertex bijections: labels can be carried along a flip path, and a minimizing alignment supplies a path. A slot-preserving alignment gives the desired upper bound.

For any other bijection, call a vertex moved if it leaves its slot, giving u and v singleton slots. Write m for the number of moved core vertices and b for the number of damaged core slots. Let b_1 count the damaged slots losing exactly one vertex. The same slot must receive exactly as many replacements as it loses. Let L be the number of disagreeing arcs with exactly one moved endpoint. For a moved vertex x, let Delta(x) be its target minus its source outdegree, and c(x) count disagreements incident to x that change its outdegree in the direction **opposite** to Delta(x) (take c=0 if Delta=0). If D_touch is the number of disagreeing arcs touching moved vertices, then
```
2 D_touch >= sum_moved |Delta(x)| + L + 2 sum_moved c(x).
```
This follows by counting each two-end disagreement twice and each one-end disagreement once, and by separating gains and losses at each moved vertex. An intact slot contributes its whole local lower bound in addition, on disjoint arcs.

Every singly damaged slot pays at least **two** one-end disagreements, so L>=2 b_1. In that slot the departing vertex sees all its stationary former neighbors as outside its target slot; the target orientation is uniform on them. The original vertex has at least one in-neighbor and at least two outneighbors in the slot, forcing at least one disagreement. The arriving vertex conversely used to see those stationary vertices uniformly and has at least one in-neighbor and two outneighbors among its new slot mates, giving at least one more. The two sets of arcs differ in their moved endpoint, and charges at distinct slots use different stationary endpoints. This argument works when the move involves a wrapper as well as a different core slot.

## 2. Every genuinely crossed alignment costs strictly more

The core score band in slot i (indexed from zero) is [3+7i,6+7i]. The wrapper scores are 1 and 7k. Thus a core-to-core move costs at least 4 in the absolute score sum. A move between u and the core costs at least 2, and between v and the core at least 1. The latter minima apply at the bottom and top slots respectively; any move involving a different slot gains at least 7. In the comparisons below note
```
2m+b_1 >= 3b + (b−b_1).
```

**Both wrappers fixed.** The score sum is at least 4m, and L>=2b_1, giving D_touch>=2m+b_1. This is already >3b if some damaged slot loses multiple vertices. Otherwise, in the highest damaged slot both departure and arrival are to or from earlier slots. Both sources of the one-end charge then use *outneighbors* of a seven-vertex seed, so that slot supplies at least four, not two. The strict inequality follows.

**Exactly one wrapper moved.** A core vertex maps to this wrapper and the wrapper maps into the core. The score sum is at least 4m−2. Each of those two moved vertices has a disagreeing arc to the other, fixed wrapper. These are extra one-end charges, and also wrong-way disagreements: moving into the minimum u loses score but gains its edge to v, and moving out of u gains score but loses its edge to v; the statements reverse for moves involving v and fixed u. Hence L>=2b_1+2 and the wrong-way count is at least 2, giving D_touch>=2m+b_1+2>3b.

**Both wrappers move and one maps to the other.** The wrapper-to-wrapper score difference is 7k−1. If there is one core exchange, the two remaining wrapper/core moves cost at least 2+1, giving a score sum at least 4(m−1)+(7k−1)+3>4m. If they just exchange each other, their two score changes are extra to 4m. Together with the one-end bound this is strict, including when m=0.

**Both wrappers exchange with core.** The score sum is at least 4m−2. If any of the four wrapper/core moves misses its extreme slot, add at least seven and obtain strictness. Otherwise for k>=2 the image of u is bottom and the image of v is top, reversing their original arc u→v. It is wrong-way at both endpoints (u increases score, v decreases). This adds at least four, so D_touch>=2m+b_1+1>3b. For k=1, exactly two core vertices move and b=1, b_1=0. The core vertex sent to u originally has at least two outneighbors in its slot, at least one of them stationary, whereas u loses to all stationary core vertices. This gives L>=1. The score bound is six, so D_touch is strictly greater than three.

Thus every crossed alignment pays strictly more than 3b on touched arcs, while the total of the local bounds for damaged slots is at most 3b. Together with the intact-slot disagreements it cannot be optimal.

## 3. Geodesics and a modular replay

Carry labels along a shortest path. Its endpoint alignment must be minimizing, with no flips that reverse back or disagree outside the final Hamming difference. That alignment fixes the slots and wrapper vertices by the theorem. Therefore every shortest path interleaves local shortest paths and never touches a cross arc. Conversely any such interleaving is shortest. The quartet fiber is an isometric product of a four-point metric, but not geodesically convex as a set: for example a local distance-three pair has no route inside the one-edge four-letter graph. The invariant loses both small-scale edges and larger-scale geodesic information; binomial cube convexity is not automatic for a richer alphabet.

Exact replay: all 126 unordered distinct endpoint pairs at k=1,2 were checked by a relabeling search through their additive bounds. Branches are pruned only when known disagreements exceed the bound or the partial degree-change sum exceeds twice the bound. The 396 full alignments meeting the bounds all preserve slots and meet the bounds exactly. The proof handles arbitrary k without enumeration.
