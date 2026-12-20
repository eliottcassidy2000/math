# Intermediate-distance mixed triangle banks via leaf cut codes

[Euler's exact distance-k construction](https://github.com/eliottcassidy2000/math/blob/f1990a958bc50e6d7fdc976036c6569f93db3e63/research/euler-bsd-quaternion-distance-k-minimum-mixed-bank.md) uses every anchor-root/leaf-pair read and enough two-root reads. Simply reducing both anchor sets to size d fails when d<k. The absent cross edges can be repaired by **cut-code measurements at a nonanchor root**, without reading every cross pair.

Take k roots and m leaves with 1≤k≤m and m≥2. For any 1≤d≤k there is a distinct mixed-triangle bank of exact switching-class distance d, with
```
d [binom(m,2)+binom(k,2)] + (k−d) U(m,d)    queries,
U(m,1) = m−1,
U(m,d) = ceil(d(m+1)/2)−d    for d≥2.
```
It uses the same labels as the [sharp trimmed quaternionic volume construction](https://github.com/eliottcassidy2000/math/blob/1f1e967d34bc9cda4c13385306d003fadeb3186e/research/bsd-quaternion-multiroot-trimmed-bank-optimal-gap.md), so the volume gap is unchanged. At d=k the known lower bound is attained. At d=1 the new count is exactly binom(k+m−1,2), the switching-space dimension, so this endpoint is also sharp. The general intermediate lower bound is not claimed attained.

## Use an anchored edge-connected graph on the leaves

Choose d anchor roots A, including a, and d anchor leaves H. Read Euler's crossed-anchor bank: every one-root/leaf-pair triangle with its root in A, and every root-pair/one-leaf triangle with its leaf in H. For every nonanchor root b, add one-root/leaf-pair queries according to the edges among leaves of a graph J on the leaves and one extra vertex *. The d edges *–h, h∈H, are already measured as triangles a,b,h. Choose J d-edge-connected with deg(*)=d and few edges.

For d=1 use a tree with * a leaf. For d=2l use the l-th power of a cycle on m+1 vertices. Removing fewer than 2l vertices cannot leave two intervals of at least l consecutive removed vertices, so the remaining cycle-power graph stays connected. For d=2l+1, l≥1, add antipodal edges on an even cycle. For an odd cycle of length 2s+1 add the s+1 edges i–(i+s), 0≤i≤s. In either case any disconnection by exactly 2l deleted vertices in the base graph would leave two surviving arcs between two gaps of length l. From every vertex of the shorter surviving arc, each available antipodal neighbor (distance floor((m+1)/2) in either direction) is on the other surviving arc. Thus the additions repair that disconnection. Vertex connectivity at least d implies edge connectivity at least d. This gives the familiar cycle-plus-antipodes graph with ceil(d(m+1)/2) edges and a degree-d vertex *; in the odd-cycle, odd-degree case just avoid its one extra-degree vertex. Relabel its neighbors by H.

## Decoder with 2t+f<d

1. For every pair of anchor roots, recover its two-root bit at every leaf using d disjoint estimates through the anchor-leaf set. This is the four-face identity: the other two required bits have anchor roots and so are already measured. Next recover all one-root bits at anchor roots with the d estimates through the anchor-root set, using those now-exact two-root bits.
2. Gauge the star at a to zero. Its one-root bits give every leaf-edge bit. Its two-root bits with the other anchor roots give their cross bits. At a nonanchor root b, denote its unknown leaf-edge-to-root bits by u_j and set u_*=0. A query b,i,j along an added leaf edge gives u_i+u_j after subtracting the already exact leaf-edge bit. A query a,b,h already present in the bank gives u_h, the bit on *–h. So the remaining problem on this root is exactly cut-code decoding on J.
3. There are d edge-disjoint paths from * to any named leaf. XOR along each path and take the majority of the surviving estimates. A faulty raw read corrupts at most one estimate for this particular leaf, so the same global bound 2t+f<d suffices. After all cross bits are exact, recover each root edge by its d anchor-leaf tests.

This yields the lower bound d on distance. A flip of a root edge has exactly d measured signs whenever k≥2, proving equality. When k=1 the only parameter is d=1 and a leaf-edge flip proves equality. Each added query is only on a leaf-to-leaf edge of J, so the edge totals give the stated count. In particular when k=o(m) the upper count is asymptotic to the same-shore edge lower bound d[binom(m,2)+binom(k,2)], uniformly in d.

The mechanism is the [rooted K₄ comparison gauge](https://github.com/eliottcassidy2000/math/commit/4a4913a5531c24b8aa9029a97034142a98e39cfb) followed by an [edge-cut mixing readout](https://github.com/eliottcassidy2000/math/blob/main/research/bott-mixing-forest-exact-cross-syndrome-tree-search.md). The nonanchor rows looked unobservable in the smaller rectangular bank because it had no connected set of *differences* tying those rows to the anchor leaves. This construction supplies only the missing contrasts.

## Exact small replay

```js
function graph(m,d){
 const n=m+1,E=[];if(d===1){for(let j=1;j<n;j++)E.push([j-1,j]);return E;}
 const l=d>>1;
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(Math.min(j-i,n-j+i)<=l)E.push([i,j]);
 if(d%2){const t=n>>1;for(let i=0;i<t+(n%2);i++)E.push([i,i+t]);}
 // If odd m+1 gives one extra-degree vertex t, 0 still has degree d.
 return E;
}
for(let n=3;n<=7;n++)for(let k=1;k<=n/2;k++)for(let d=1;d<=k;d++){
 const m=n-k,E=graph(m,d),H=E.filter(a=>a[0]===0).map(a=>a[1]-1),tri=[];
 if(H.length!==d)throw Error("root degree");
 for(let r=0;r<d;r++)for(let i=k;i<n;i++)for(let j=i+1;j<n;j++)tri.push([r,i,j]);
 for(let r=0;r<k;r++)for(let s=r+1;s<k;s++)for(let h of H)tri.push([r,s,k+h]);
 for(let r=d;r<k;r++)for(let [i,j] of E)if(i)tri.push([r,k+i-1,k+j-1]);
 let N=0;const F={};for(let i=1;i<n;i++)for(let j=i+1;j<n;j++)F[i+","+j]=1<<(N++);
 const g=(i,j)=>F[i+","+j]||0, Q=tri.map(([i,j,k])=>g(i,j)^g(i,k)^g(j,k));
 let dist=Infinity;for(let u=1;u<1<<N;u++){let q=0;for(let s of Q){let z=s&u,b=0;for(;z;z&=z-1)b^=1;q+=b;}dist=Math.min(dist,q);}
 if(dist!==d||tri.length!==d*(m*(m-1)+k*(k-1))/2+(k-d)*(E.length-d))throw Error([n,k,d,dist]);
}

```
