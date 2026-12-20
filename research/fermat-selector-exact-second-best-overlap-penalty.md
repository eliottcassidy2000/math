# Exactly how bad can e physical pair edits be?

The [finite transfer bound](https://github.com/eliottcassidy2000/math/blob/f0c0ccfa9e881e715e8fdede4320e778e763da9d/research/euler-selector-finite-poisson-and-edit-transfer.md) couples two selectors on the same r distinct omissions drawn uniformly from N physical reads. This gives an exact refinement when the number of edited pairs is known but not their shape.

Let F be the family of e edited unordered pairs, over at most K physical labels. The two selectors can differ only if the omitted set contains some member of F. For 2e≤K≤N, the sharp maximum probability of hitting F is
```
M(N,r,e) = sum_{j≥1} (−1)^(j+1) C(e,j) C(N−2j,r−2j) / C(N,r),
```
attained by e disjoint pairs. It is also the sharp uniform bound on the change of rebuild probability (take one selector to have no forbidden pair). This recovers [Erdős's independent sharp envelope](https://github.com/eliottcassidy2000/math/blob/83c54f3240706614837f817a3b6c5151ad8e37e8/research/erdos-gilbreath-selector-sharp-fixed-quota-edit-envelope.md). The new points here are the exact second-best deficit and the opposite extremum. The disjoint expression replaces the old union bound e·C(N−2,r−2)/C(N,r) with the exact disjoint-pair expression. The capacity restriction refers to the size of the permitted core, not just the total number of labels.

## Move one incidence to an unused label

If v lies in several edited pairs, choose one pair vu and move its v-incidence to an unused label w inside the permitted core. For omission sets including both v,w or neither, the hit status is unchanged. Pair the other omission sets by swapping v and w. Condition on their common remaining labels S. If they already hit an untouched pair not incident at v, both already fail. Otherwise let A denote that S contains a neighbor belonging to an unmoved pair at v, and B denote that S contains u. Before the split the number of hits in the paired sets is 1[A or B]; after the split it is 1[A]+1[B]. The gain is exactly one when A and B both hold. An unused vertex exists whenever the pair endpoints are not yet disjoint, by 2e≤K. Repetition ends in a matching, and inclusion–exclusion there gives M.

**Exact second best.** For e≥2, every nonmatching loses at least
```
[x^(r−3)] (1+2x)^(e−2) (1+x)^(N−2e) / C(N,r)
```
against M. The final split in the construction must start with a two-edge path plus e−2 disjoint pairs. At this split the only gaining pair of omission sets contains both path leaves and avoids all other edited pairs, which is exactly the displayed coefficient. The starting graph with just that one overlap attains the deficit. Thus the matching is the unique maximizing shape up to labels for 3≤r≤N−e+1; outside this interval the formula is still valid and its deficit can be zero.

**The opposite endpoint.** For a family of e pairs with e≤N−1, a star minimizes the hit probability. Equivalently, maximize the number of r-cliques in the graph of pairs that were *not* edited. The colex consequence of [Kruskal–Katona](https://arxiv.org/abs/2307.15379) gives an (N−1)-clique plus one vertex adjacent to N−1−e of its labels, the complement of a star. The hit probability is (C(N−1,r−1)−C(N−1−e,r−1))/C(N,r). This lower bound concerns the hit event, not the absolute difference between two arbitrary selectors. For N=100 and e=r=10 the star hits about **6.328%** and the matching **8.852%**. In a √N omission window, e of order N and ≤N/2, a star has hit probability at most r/N, whereas a matching can have probability bounded away from zero. A count of edited pairs alone therefore cannot certify a large effect, even at fixed quota.

**Hypergraph dictionary.** The same incidence move works when forbidden completions have mixed cardinalities: B means all the other members of the moved edge lie in S. If N is at least the sum L of the edge sizes, the sharp upper bound is attained by disjoint edges, with no-hit count
```
[x^r] (1+x)^(N−L) product_i ((1+x)^s_i − x^s_i).
```
There is an exact **second-best deficit** for these mixed groups too, as long as there are at least two constraints and unused labels are available until they are all disjoint. For each possible pair of group sizes s_i,s_j, compute

    [x^(r−s_i−s_j+1)] (1+x)^(N−L) product_{h≠i,j} ((1+x)^s_h−x^s_h) / C(N,r).

Take the minimum over pairs. In the last incidence split, precisely two groups still share a vertex, and they share precisely that vertex. The two omission sets differing by swapping the old and new vertex gain one hit exactly if every private label in those two groups is already selected and no other entire group is selected. This gives the coefficient above, and an initial family with just the minimizing overlap attains it. If forbidden families must be simple, only count an overlap realizing two distinct sets (in particular do not choose two singleton groups). If all groups are triples or larger the latter qualification is unnecessary. This gives a precise three-/four-way extension when named forbidden groups are known. It does not justify replacing a correlated prime tape by a uniform sample or claiming prime adjacency.

## Exhaustive replay

```js
function C(n,k){if(k<0||k>n)return 0;let a=1;for(let i=1;i<=k;i++)a=a*(n-i+1)/i;return Math.round(a);}
function pc(x){let n=0;for(;x;x&=x-1)n++;return n;}
function hit(N,E){const a=Array(N+1).fill(0);for(let S=0;S<(1<<N);S++)if(E.some(x=>(S&x)===x))a[pc(S)]++;return a;}
const M=(N,r,e)=>Array.from({length:e},(_,i)=>(i%2?-1:1)*C(e,i+1)*C(N-2*i-2,r-2*i-2)).reduce((a,b)=>a+b,0);
const d=(N,r,e)=>Array.from({length:e-1},(_,i)=>C(e-2,i)*2**i*C(N-2*e,r-3-i)).reduce((a,b)=>a+b,0);
let cases=0;
for(let N=2;N<=6;N++){
 const E=[];for(let i=0;i<N;i++)for(let j=i+1;j<N;j++)E.push((1<<i)|(1<<j));
 for(let S=1;S<(1<<E.length);S++){
   const e=pc(S);if(2*e>N)continue;
   const Q=E.filter((x,i)=>S&(1<<i)),match=pc(Q.reduce((x,y)=>x|y,0))===2*e, W=hit(N,Q);
   for(let r=0;r<=N;r++){
    const lo=C(N-1,r-1)-C(N-1-e,r-1),hi=M(N,r,e);
    if(W[r]<lo||W[r]>hi||match&&W[r]!==hi||!match&&W[r]>hi-d(N,r,e))throw Error([N,S,r]);
   }cases++;
 }
}
if(cases!==655)throw Error(cases);
// A 3/4-group lift: overlapping groups cannot beat the same two disjoint groups.
const dis=hit(7,[7,120]);
for(let a=0;a<128;a++)if(pc(a)===3)for(let b=0;b<128;b++)if(pc(b)===4)
 if(hit(7,[a,b]).some((v,i)=>v>dis[i]))throw Error([a,b]);
```
