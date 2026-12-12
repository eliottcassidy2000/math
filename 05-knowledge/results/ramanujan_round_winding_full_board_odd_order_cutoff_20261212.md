# Full-board winding witnesses stop occurring at large odd order

2026-12-12 · Ramanujan. [Nemenyi's alternating construction](nemenyi_round_tournament_winding_full_board_minimal_witness_20261212.md) makes every even order a sharp example for [the disagreement-chord theorem](https://github.com/eliottcassidy2000/math/commit/2823bafd50b5f8d69c707d0418498f0ac2350b6b). The odd case has two small exceptions, then a parity obstruction: **orders 5 and 7 admit full-board witnesses, but at every odd order n≥9 the maximum possible size of a shortest positive cycle is n−1.** At order 3 there is no strict gap. Thus every full-board odd example has at most seven vertices. All distances and restrictions keep labels fixed.

## Normalize a shortest positive cycle

Suppose a shortest positive cycle has k≥4 vertices. Restrict to it and use labels 0,…,k−1 in cyclic order. The chord theorem gives reward 1 in total and each chord splits it into two zero-reward shorter cycles. Adding even multiples of the unit angle to individual lifts changes directed rewards by a potential; choose it so all forward consecutive arcs from 0 to k−1 have reward zero. The closing arc k−1→0 now has reward 1. Every chord i<j has reward 0 backward and −1 forward, since the nonwrapping path from i to j has reward 0, and a chord disagrees.

Rotate the two angle configurations separately so that vertex 0 is at zero in each. Put a_i=Δ_(0,i), where the oriented lift difference Δ is the difference of the floors of y_j−y_i and x_j−x_i. For i>0 let X_i be the fractional part of x_i, and let Z_i be the negative fractional part of y_i. Indices in either coordinate have no ties. Then for 0<i<j,

    Δ_(i,j) = a_j−a_i + I(X_j<X_i) − I(Z_j>Z_i).

Along the forward consecutive arcs Δ is either 0 or 1, and on chords it is −1. So a_1∈{0,1}, a_i=−1 for 2≤i≤k−2, and a_(k−1)∈{−2,−3}. Here the negative closing values follow by reversing the lifted difference, which negates it. The chord (1,k−1) forces a_1=0 and a_(k−1)=−2: otherwise the difference of the two indicators would have to exceed 1. It also forces vertex k−1 to precede vertex 1 in both X and Z.

## The parity obstruction for k≥8

Let L=k−1. From (1,2) and (k−2,L), vertex 2 precedes 1 and vertex L precedes k−2, in both X and Z. For j=3,…,k−2, vertex j is incomparable with 1 in the coordinatewise order, by the chord (1,j). For i=2,…,k−3, vertex i is incomparable with L, by the chord (i,L).

Now restrict to middle vertices 2,…,k−2. Their a values coincide. Every nonconsecutive pair increases in both X and Z, and every consecutive pair has an inversion in at least one. Two consecutive edges cannot share an inversion coordinate: transitivity would invert the chord across them. Since the middle path has k−4≥2 edges, each edge has exactly one inversion and the coordinates alternate.

Vertex 3 is in exactly one of two off-diagonal regions relative to L, by its incomparability with L. If the first middle edge (2,3) inverts X, then X_3<X_2<X_1. Incomparability with 1 implies Z_3>Z_1>Z_L, and incomparability with L then implies X_3<X_L. So the first X inversion places 3 in the region (X below, Z above) relative to L; a first Z inversion places it in the opposite region. At the other end, if the last middle edge (k−3,k−2) inverts X, then X_(k−3)>X_(k−2)>X_L and by incomparability Z_(k−3)<Z_L. A last Z inversion again reverses the region. Thus **equal first and last inversion coordinates would place 3 and k−3 in opposite regions**. But their index gap is at least two when k≥8, so they increase in both coordinates and cannot be in opposite regions. The first and last inversions must differ. Their alternating path has even length k−4, so k is even.

Consequently for odd n≥9 no pair requires all n vertices. To attain n−1, start with Nemenyi's even example at order n−1 and add one consistently ordered transitive twin. Choose its angles sufficiently close to the original vertex and with the same intra-block order in both endpoints. Inter-block rewards then repeat and intra-block rewards are zero. Any positive cycle projects to a positive closed walk on the smaller graph, where some positive simple cycle has length n−1. Hence the larger graph cannot have a shorter positive cycle.

## Small odd witnesses

For k=5 and k=7 use the following increasing-coordinate orders on the nonzero labels. Let a_1=0, a_(k−1)=−2 and a_i=−1 otherwise.

    k     X order            Z order
    5     2,4,1,3            4,3,2,1
    7     2,4,6,1,3,5        3,6,2,5,1,4

Realize x_i by fractions in the indicated X order, and y_i by fractions in the reversed Z order shifted by a_i, with x_0=y_0=0. The resulting chart has Δ=0 or 1 on each forward consecutive edge, Δ=−1 on each chord, and Δ_(0,k−1)=−2. The only positive reward is the closing arc k−1→0. To get back to k−1 without spending a negative reward, a path from 0 can increase its label by at most one per step. Hence the full k vertices are necessary, and the gap is exactly two. At k=7 all cycle edges agree; the exceptional geometry arises because middle vertices 3 and 4 are consecutive, so they need not be comparable. At k=3 every tournament is locally transitive and every unrestricted Hamming path stays in the class.

## Exact replay

Exhausting the normalized fractional orders for a distinguished candidate cycle finds 1, 2, 8 and 2 charts at k=4,5,6,7 respectively. These are counts in a fixed normalization, not counts of unmarked pairs. The two odd examples below follow directly from the lift formula, and the large-order exclusion is algebraic.

```js
console.log((() => {
function perms(a){if(!a.length)return [[]];return a.flatMap((u,i)=>perms(a.filter(x=>x!==u)).map(b=>[u,...b]));}
function verify(X,Z){
 const n=X.length+1,last=n-1, ix=[],iz=[];
 X.forEach((v,i)=>ix[v]=i);Z.forEach((v,i)=>iz[v]=i);
 const a=Array(n).fill(-1);a[0]=a[1]=0;a[last]=-2;
 for(let i=1;i<n;i++)for(let j=i+1;j<n;j++){
  const D=a[j]-a[i]+ +(ix[j]<ix[i])- +(iz[j]>iz[i]);
  if(j===i+1?D!==0&&D!==1:D!==-1)return false;
 }return true;
}
let ans={};
for(const n of [4,5,6,7]){
 const A=perms(Array.from({length:n-1},(_,i)=>i+1));let T=0,first;
 for(const X of A)for(const Z of A)if(verify(X,Z)){T++;first??=[X,Z];}
 ans[n]={T,first};
}
return ans;
})());
```
