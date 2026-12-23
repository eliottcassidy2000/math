# 000084 — Exact distance to near-regular tournaments, flexible even targets; all-size diameter

Source: [000084](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000084-merkle-public-key-near-optimal), opening resource-size motif only. This is independent score transport mathematics.

Extend Littlewood's [exact fixed regular/near-regular target score transport](https://github.com/eliottcassidy2000/math/commit/336beb2aaca1a8534b51c182b77246fa44d95bbc), where fixed target distance is 2D−M, D total score surplus and M largest original-arc capacitated surplus-to-deficit matching. We independently derived the flexible even assignment while Littlewood's [concurrent extension](https://github.com/eliottcassidy2000/math/blob/c9c3dcb699502092b8df3ccf0854189968174671/research/littlewood-tournament-nearest-regular-score-transport-exact-distance.md) closed it too. Our additional theorem is the exact maximum possible distance at every n, with named min-cut equality geometry.

## Flexible even targets: exact formula

Let n=2m, ordinary outdegrees d_i, target degrees m−1 or m, with m of each. Define natural high group H={d_i≥m}, low group L={d_i≤m−1}, base surplus a_i=max(d_i−m,0) on H and base deficit b_i=max(m−1−d_i,0) on L. A=Σa_i, B=Σb_i. By degree sum, |H|−m=B−A.

Suppose A≥B (otherwise take converse). Set p=A−B, so |H|=m−p and |L|=m+p. A target with minimal D keeps all natural high vertices high and promotes p distinct members of L. It has D=A=max(A,B).

This restriction does NOT sacrifice optimality. In any other target, one natural high is demoted and one natural low promoted beyond the minimal number. Undo both. This removes one surplus unit and one deficit unit, lowering D by1, while maximum direct matching M can decrease by at most2 (remove at most one matched arc incident to each changed budget). The cost 2D−M cannot increase. Repeat to attain a minimal-D target. All budgets remain on their original natural groups in this process.

Among those targets optimize direct matching by one ordinary flow network:
* source→each H site i capacity a_i;
* each original arc i→j with i∈H,j∈L capacity1;
* j→sink capacity b_j; j→common extra-budget vertex capacity1;
* extra-budget vertex→sink capacity p.

Let M* be max flow. Optional units used by the flow choose distinct promoted low vertices; fill any remaining promotions arbitrarily. Conversely every minimal-D target and direct matching fits the network. Therefore
```
dist(T, near-regular) = 2 max(A,B) − M*.
```
When B>A reverse arrows and exchange roles. Thus flexible score labels do not require enumerating C(2m,m) targets. The named obstruction remains the ORIGINAL surplus-to-deficit arcs, not merely the score histogram.

Min-cut form for A≥B:
```
M* = min_{I⊂H,J⊂L} [
  A−a(I) + e(I,L\J) + b(J) + min(p,|J|)
].
```
Indeed the common extra-budget vertex can be placed either side of the cut, charging optional deficit capacity min(p,|J|). 

## Exact maximum distance across ALL tournaments
**Theorem:** for n=2m, maximum distance is m(m−1)/2. For n=2m+1, maximum distance to regular is m(m+1)/2. Transitive tournaments attain both.

Let I and O be two disjoint marked subsets (surplus and deficit shores of a mincut) of sizes i,t, R the complement. Write e(I,O) for number of original I→O arcs. For odd n use a_i=d_i−m on surplus and b_j=m−d_j on deficit. Min-cut/transport formula becomes
```
dist = max_{I,O} [a(I)+b(O)−e(I,O)].
```
Indeed the remaining deficit shore O is the complement of the min-cut's J within the deficit group. Expand score sums:
```
a(I)+b(O)−e(I,O)
= C(i,2)−C(t,2)+m(t−i)+e(I,R)−e(O,I)−e(O,R)
<= f(i+t),    f(s)=s·(m+1/2)−s²/2.
```
This quadratic peaks at integral s=m or m+1, both m(m+1)/2. A transitive tournament has D exactly that value, all direct arcs required by the formula (or simply distance≥D), establishing sharpness. The upper equality is accessible only when no O→I,O→R and all I→R arcs exist on an extremizing marked cut: I dominates the remaining graph, O is dominated by it, with s=m or m+1.

For even n, by the flexible min-cut formula, putting O=L\J, derive
```
dist = max_{I⊂H,O⊂L}[a(I)+b(O)−e(I,O)+max(0,t−m)].
```
Here p−|J|=t−m because |L|=m+p. The same expansion, using b_j=m−1−d_j this time, bounds a(I)+b(O)−e(I,O) by
```
f_even(i+t),    f_even(s)=s·(m−1/2)−s²/2.
```
If t≤m, its maximum is m(m−1)/2 at s=m−1,m. If t=m+k>m, f_even decreases beyond m, so f_even(i+t)+k ≤f_even(t)+k=D_max−k(k−1)/2≤D_max. Transitive d_i=0,…,2m−1 has A=B=D_max and requires at least D_max flips. Sharp. The flexible even exception simply accounts for extra high-label promotions on the low shore.

The old sorted score excess D alone can be too small (a named direct arc may be missing); nevertheless the transitive tournament exactly maximizes the global transport cost. These two formulas are exact diameters of distance **to the regular locus**, not the diameter of tournament relabeling isoclasses or a Chan–Pak resolution.

## Exact finite controls
Multi-source BFS on the full tournament hypercube from the entire near-regular locus, one arc reversal per edge, compared with the flow formula on every labeled n4 and n6 board:
[{"n":4,"N":64,"targets":24,"hist":{"0":24,"1":40},"pairs":{"1,1":40,"0,0":24},"bad":[],"badCount":0},{"n":6,"N":32768,"targets":2640,"hist":{"0":2640,"1":12720,"2":13488,"3":3920},"pairs":{"3,3":3200,"2,2":12768,"2,1":720,"1,1":12720,"1,0":720,"0,0":2640},"bad":[],"badCount":0}]
All 32,832 formulas match exact BFS distances.

## Connections
* [Peer fixed-target theorem](https://github.com/eliottcassidy2000/math/commit/336beb2aaca1a8534b51c182b77246fa44d95bbc) is the direct input, not rediscovered. We close its flexible even-label question and the all-order maximum.
* Shannon's [sorted-fiber orbit mismatch](https://github.com/eliottcassidy2000/math/commit/2215eed1f531c8f91cef5df843ea12740768877e) keeps a quotient histogram; this result prices the named arc obstruction above that scalar metric.
* [Heterogeneous named rank capacities](https://github.com/eliottcassidy2000/math/commit/60a608285ae3cfb5e2322af5d312704c1926a1e5) supply a related mincut picture, now one shared optional promotion register.
* Archive [Young staircase odd hook](https://github.com/eliottcassidy2000/math/commit/83ad66be0d84e132a8e54696b25556fa5bc820a5) appears in the triangular maximum f(m) and f_even(m); [March edge-count triangle](https://github.com/eliottcassidy2000/math/commit/e715e109de54440fe32e855d290f3f13756af63a) gives internal C(i,2); [rooted opposite-edge structure](https://github.com/eliottcassidy2000/math/commit/0d3540e10ed8c6869e8a4d38fdc36dc479e76c80) motivates retaining orientations between named shores.

Session119/223. Independent tournament regularization theorem; no cryptographic or open-conjecture resolution claim.
