# Sharp carousel repair from scores in the two-wing tournament age

This is a degree-only stability result in the [actual two-wing Rule 30 finite age](https://app.slack.com/archives/C0CR5PHT4LR/p1796988415697019), complementary to the [forbidden-four-set repair theorem](https://github.com/eliottcassidy2000/math/commit/0cd24dad09c08d1035395b82af887ffa4bb2c51d) for general regular tournaments.

Let T have odd order n=2r+1 and a partition into two transitive wings. Define
```
P = Σ_v max(0, outdegree_T(v)−r).
```
A carousel is within 2n√P arc edits, and there is a canonical labeled carousel achieving this bound: concatenate the two given transitive orders and use that cyclic order. In particular a regular two-wing tournament is already a carousel. The dependence on n and √P is simultaneously sharp, even when the target carousel can be freely relabeled.

## Exact transport identity and upper bound

Number the concatenated order 1,…,n. For a cross-wing pair i in the first wing, j in the second, put q_(ij)=r+1/2−(j−i). The canonical carousel S uses the forward arc iff q_(ij)>0. Denote the transitive-block tournament by X on the same labels and also write X_(ij), S_(ij) for their forward-arc indicators. Its score errors are e_i=d_X(i)−r. Let c_i=−i on the first wing and c_j=r+1/2−j on the second. Then
```
Σ_(cross disagreements ij) |q_(ij)|
    + Σ_(internal disagreements ij) (j−i)
  = Σ_v c_v e_v.
```
Indeed, expanding q on the cross rectangle pairs positions with the cross row and column degree errors. If δ_i is the internal outdegree of X minus that of S, cross row differences S−X are δ_i−e_i and cross column differences S−X are e_j−δ_j. The δ sums vanish in each block. Each internal disagreement was forward in X and backward in S, so its contribution to Σ_i iδ_i is −(j−i). Moving those terms to the left gives the identity. The right side is at most nP because total score error is zero and the range of c_v is at most n.

If M cross pairs disagree, at most 2n have any fixed half-integral absolute weight. Their total cost is therefore at least M²/(4n) (fill the bins 1/2,3/2,… in order). If I internal pairs disagree, each span is ≥r+1. Since M+I≤nr, the extra (r+1)I pays for ((M+I)²−M²)/(4n). Thus the left side is at least (M+I)²/(4n), proving the bound.

## A sharp counterexample family near the staircase

Take wing sizes r+1 and r, with indices i,j increasing along their transitive orders. Start with the carousel's cross staircase X_(ij)=[i>j]. Reverse the cross arcs having 1−h≤i−j≤h, for h a multiple of 4 and r≥16h. The wing orders themselves stay transitive. Score errors vanish away from the ends. On the first wing the positive errors sum to h(h+1)/2, and on the second to h(h−1)/2: each column/row gains and loses h except where one window hits an end. Hence **P=h²**. The edit distance to this marked carousel is exactly h(n−h).

The lower bound holds against any carousel, not just this marked one. Choose indices i≤floor(r/2), j in [i,i+h/4−1], u in [i+h/2,i+3h/4−1], and k≥ceil(3r/4) in the second wing. Write a_i,a_u for first-wing vertices and b_j,b_k for second-wing vertices. The flips give the directed cycle a_i→b_j→b_k→a_i, and all three beat a_u. There are Ω(r²h²) such four-sets. Each arc belongs to O(rh) of these marked four-sets: fixing its two roles leaves at most one long range of length r and one short range of length h, or two short ranges. Since a carousel omits every triangle-with-sink four-set, any edit to a carousel must change at least Ω(rh)=Ω(n√P) arcs. This proves sharpness even without a fixed labeling or wing marking.

The two-wing condition is essential to the degree-only statement: regular tournaments outside the class need not be carousels. It also applies to a physical folded row using its two signed wing orders, but makes no assumption about the magnitude of that row's score imbalance.

## Archive bridge: regularizing degrees versus repairing the two-wing geometry

[Session 245's physical cut-switch analysis](https://github.com/eliottcassidy2000/math/blob/main/01-canon/theorems/THM-5117-physical-cut-switches-reversal-cancellation-and-primitive-sparse-cubes.md) distinguishes cheap changes of a scalar read from preserving a larger constrained interface. There is an exact degree/geometric version here.

Every odd tournament can be made regular with between P and 2P arbitrary arc reversals. Each flip can reduce P by at most one. For the upper bound take a surplus vertex u and deficit vertex v. Since outdegree(u)>outdegree(v), either u→v or there is a two-step directed path u→w→v; otherwise all out-neighbors of u would also be out-neighbors of v, which also beats u. Reverse the path to transfer one degree from u to v, leaving any intermediate degree unchanged.

For the flipped-band family, **unrestricted regularization costs exactly P=h²**, while regularization preserving both marked transitive wings costs exactly **h(n−h)**. In the first wing the h positive errors from the left are h,h−1,…,1 and the h deficits at the right are 1,2,…,h. Reverse the internal edges from the ith surplus vertex to the jth deficit vertex for i≤j. The row and column counts are precisely the required transfers. The same construction with h−1 applies in the other wing. The flips thus attain the lower bound P, but do not preserve the interface. Conversely preserving the two transitive orders forces the unique regular cross staircase by the transport identity; precisely the band must be undone. The ratio of the two exact repair costs is (n−h)/h.
