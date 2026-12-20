# At twice the prism distance: exact number of failing erasure patterns

Extend [Hardy's 2d−1 count](https://github.com/eliottcassidy2000/math/blob/cf3a591f7e594970387991df4c91dbc91456934b/research/hardy-prism-second-shell-closed-count.md) for the cyclic insertion prism H=G□K₂, where G has two n-vertex shores and consecutive offsets 0,…,d−2. Assume n≥d≥4 and that the old bank is decoded. Put v=4n and M=2nd. Among erasure sets of size exactly 2d the failing count is
```
v C(M−d,d) + M C(M−2d+2,2) − 2M(M−2d+1) − [C(v,2)−M] + E
```
where
```
E = [n=d]                                 when d≥5;
E = 26n + n(n+3)/2 + 6[n=4]              when d=4.
```
For the 32-read insertion with n=d=4 this is **336,436** failing eight-erasure sets, verified independently by listing cut supersets. This is a failure count for one insertion block, not the full arithmetic comparison.

## Counting the unions

Through weight 2d−1, the only positive cut supports are stars (weight d) and cuts of adjacent vertex pairs (weight 2d−2). Their counts and the gap are from Hardy and [Littlewood](https://github.com/eliottcassidy2000/math/blob/918351e4249397170af408a0f36f3086b1c9da76/research/bsd-cyclic-prism-first-three-cut-weights.md). A pair of stars overlaps in an erasure set of size 2d iff it is either adjacent and its (2d−1)-edge union is extended once, or nonadjacent and its union is the whole erasure. There is no triple overlap since 3d−3>2d.

Two distinct adjacent-pair cut supports cannot coexist at this budget. Their XOR would have weight at most four, which is impossible for d≥5. At d=4 it would have to be a star, but an XOR of two two-vertex cuts comes from an even vertex set; on the even-order connected prism neither a singleton nor its complement is even.

A star and an adjacent-pair cut coexist only when the star is at an endpoint of the pair: any third vertex touches at most one of its endpoints because the prism is triangle-free, while coexistence needs at least d−2 common edges. At the two endpoints, the required union is the same (the adjacent stars' union). Thus star/second-shell overlap subtracts M(M−2d+1) on top of the star/star correction. Nonadjacent-pair cuts at weight 2d are already counted as unions of two stars. No other weight-2d cut can contain a star, since their XOR would be a second star and the original cut would be a nonadjacent pair. Nor can it contain a second-shell support, because their XOR would have weight two. The number of new erasure patterns is therefore precisely E.

## The genuinely new weight-eight patterns at d=4

For d≥5, Littlewood's weight-2d classification leaves only the full layer cut when n=d. For d=4 the cubic base has singleton three-cuts and no K₂,₃: distinct cyclic three-neighborhoods cannot coincide. With one trivial layer, choose it empty by complementation. A subset of t vertices on the other costs 4t−2e(S); a cost-eight partial layer has t≤5 because its horizontal cut costs at least three. For t=3 it is a path, for t=4 a four-cycle, and t=5 would require the forbidden K₂,₃. Two partial layers have horizontal costs at least three each. The (3,3) case gives a nonadjacent pair; (3,4) or (4,3) requires vertical difference one and gives a three-vertex path with a rung; (4,4) requires the same base four-cut in both layers. A cost-eight (3,5) possibility would require identical vertex sets of different horizontal costs, impossible. Two trivial layers give the all-rung cut only at n=4.

There are 24n paths, counted by their unique center and a pair of its four neighbors. There are 2n+4[n=4] horizontal four-cycles: on each base for n≥5 exactly the n adjacent pairs of left vertices have two common neighbors; at n=4 all six do. To count base four-cuts, write their cost as Σ_(j=0)^2 |(A+j)△B|. The three even summands must be a permutation of (0,2,2) or (0,0,4). In the first case the zero at the middle shift gives every proper nonempty cyclic interval A, for n(n−1) oriented choices. A zero at either endpoint forces an interval with one element or one missing element, adding 4n oriented choices. The two-zero case requires alternating A on n=4, adding two orientations. Halving gives n(n+3)/2+[n=4] unoriented base four-cuts. Adding the all-rung exception proves E at d=4.

## Small-cut replay

```js

function shell(n,d){
 const mask=(1<<n)-1,N=mask+1,H=N*N,pc=new Uint8Array(H);for(let x=1;x<H;x++)pc[x]=pc[x>>1]+(x&1);
 const G=new Uint8Array(H),low=[];
 for(let a=0;a<N;a++)for(let b=0;b<N;b++){let y=a,w=0;for(let j=0;j<d-1;j++){w+=pc[y^b];y=((y<<1)&mask)|(y>>(n-1));}G[a*N+b]=w;if(w<=2*d)low.push(a*N+b);}
 const W={};for(const S of low)if(S<H/2)for(const T of low){let w=G[S]+G[T]+pc[S^T];if(w<=2*d)W[w]=(W[w]??0)+1;}
 const v=4*n,M=2*n*d,E=d===4?26*n+n*(n+3)/2+6*(n===4):+(n===d);
 if(W[2*d]!==v*(v-1)/2-M+E)throw Error(JSON.stringify([n,d,W,E]));
 return [n,d,W[2*d],E];
}

for(let n=4;n<=9;n++)for(let d=4;d<=n;d++)shell(n,d);
```
