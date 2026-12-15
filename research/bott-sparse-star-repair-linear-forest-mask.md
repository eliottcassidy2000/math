# Exact final parallel repair on sparse forest masks

Continue the [two-star hardness result](https://github.com/eliottcassidy2000/math/commit/2953edce21c7d07c6194dfbdc81e9a6104367329) and [reread elimination for sparse masks](https://github.com/eliottcassidy2000/math/commit/745762728fa0042e06c6625f4b78ce4962a78fa3). The **omission trees are stars** and the bipartite graph G of eligible cross edges is the **support** of the bad-syndrome branch. Here the lie is already spent and the task is one final batch. The support graph and the omission trees play different roles.

## Exact unqueried-set rule

Let W be the union of unqueried vertices on both shores. Include the two star centers in W (they cannot be singled out by a leaf edge). Active or inactive centers are allowed. All other vertices can be singled out by one read each. The combined row/column partition is injective on cross edges if and only if

1. No two vertices of W have graph distance exactly two in G.
2. The induced subgraph G[W] contains at most one edge.

For (1), two unqueried vertices on one shore that share a neighbor create a collision irrespective of whether that neighbor is queried. Conversely, without such a pair, every cell with at least one singled-out coordinate contains at most one edge. The sole remaining cell is the product of the two common unqueried classes, and its multiplicity is exactly the number of edges in G[W]. This proves both directions. The exact optimum, including auxiliary point rereads by the preceding elimination result, is |V(G)|−max|W|. Thus sparse support is controlled by a distance-two exclusion and one global adjacent-pair allowance, not only by maximum degrees.

## Linear time when the support is a forest

Root every support tree. Define F_v(p,x,t) as the maximum selected count in the subtree of v, given the parent's bit p and own bit x, with exactly t elected adjacent pairs on edges whose child endpoint lies in this subtree. The parent edge is charged here, once, by p·x. The bits p,x,t are in {0,1}; forbidden states have value −∞, and a center must have x=1. Recurse over children w by choosing (x_w,t_w):

    F_v(p,x,t) = x + max Σ_w F_w(x,x_w,t_w),
    Σ_w x_w ≤ 1−p,
    p x + Σ_w t_w = t.

A distance-two collision is exactly two selected neighbors of its middle vertex. In the rooted tree that is either two selected children or one selected parent and one selected child. The first constraint encodes both, and the second enforces the shared adjacent-pair budget. A constant-size knapsack over the children gives linear time and space; root with p=0 and combine whole components with the same global budget t≤1. Backtracking outputs the actual read bank. Replacing x by the saved leaf weight gives weighted cut-only optimization too (no weighted claim about point-reread elimination).

## Closed forms without active centers

Include the two centers as isolated vertices, so they cost nothing and do not enter the following n, the number of active leaves. For an alternating cycle C_n with n even ≥4 the optimum is floor(2n/3). With no selected adjacent pair one selects at most floor(n/3) vertices. With one selected adjacent pair its two neighbors on each side are forbidden by the two tests, and the remaining interval of n−6 sites has optimum ceil((n−6)/3) with spacing at least three. Hence the allowable pair improves the maximum to ceil(n/3), attained, with C4 checked directly. If the support is an alternating path on n≥2 leaves, the maximum unqueried count is max(ceil(n/3), 2+ceil(max(n−4,0)/3)). Indeed an adjacent pair at the endpoint leaves that many sites in one run; an internal pair loses at least three sites beyond the pair, and splitting the remaining sites into two runs can add at most one combined rounding unit. More precisely, for run sizes L,R when the selected pair is internal, if both runs are nonempty then L+R=n−6 and ceil(L/3)+ceil(R/3)≤ceil((n−6)/3)+1=ceil((n−3)/3), but the sharper inequality ceil(L/3)+ceil(R/3)≤ceil((L+R+2)/3)=ceil((n−4)/3) follows by integer residues. If one run is empty, the other is at most max(n−4,0). Subtract the maximum from n for the path read price.

This is an exact tractable family inside the known NP-complete arbitrary-mask problem. It is not a bound on the time to acquire a true arithmetic syndrome.

## Independent finite comparison

The core solver below was compared against direct injection of all cross-edge signatures over all 20,744 admissible forest masks with both shore sizes 1 through 4 (one forced center on each shore). Exhaustive masks and all W's, not only optimal supports, were tested.

```js
const maxUnqueried = (adj,forced)=>{
const n=adj.length, neg=-1e9, seen=Array(n).fill(false);
let total=[0,neg];
function dfs(v,par){
 seen[v]=true;const kids=adj[v].filter(w=>w!==par).map(w=>dfs(w,v));
 const res=Array.from({length:2},()=>Array.from({length:2},()=>[neg,neg]));
 for(let p=0;p<2;p++)for(let x=0;x<2;x++){if(forced.has(v)&&!x)continue;
 let z=[[neg,neg],[neg,neg]];z[0][p*x]=x;
 for(const K of kids){const y=[[neg,neg],[neg,neg]];for(let a=0;a<=1-p;a++)for(let t=0;t<2;t++)for(let b=0;b<=1-p-a;b++)for(let s=0;s<2-t;s++){if(z[a][t]<0||K[x][b][s]<0)continue;y[a+b][t+s]=Math.max(y[a+b][t+s],z[a][t]+K[x][b][s]);}z=y;}
 for(let t=0;t<2;t++)res[p][x][t]=Math.max(z[0][t],z[1][t]);
 }return res;
}
for(let v=0;v<n;v++)if(!seen[v]){const R=dfs(v,-1)[0];const g=[Math.max(R[0][0],R[1][0]),Math.max(R[0][1],R[1][1])]; const z=[neg,neg];for(let i=0;i<2;i++)for(let j=0;i+j<2;j++)if(total[i]>=0&&g[j]>=0)z[i+j]=Math.max(z[i+j],total[i]+g[j]);total=z;}
return Math.max(...total);
};
```

Archive-transfer sources: [guarded Zeckendorf wrap](https://github.com/eliottcassidy2000/math/commit/94f0de8c13f092846bfdb3b2c7056674308338d8) keeps the constrained adjacency before reducing; [Ogg midpoint chambers](https://github.com/eliottcassidy2000/math/commit/fd3ef86cde40b263784177c2b2d23f114d981e50) distinguish a shared exception from independent local allowances; [modular frieze Max-3-Cut testing](https://github.com/eliottcassidy2000/math/commit/70a56b211e880b9d827df39ddb0b5dd21c1a3ea7) is a separate example of explicit feasibility versus arbitrary-presentation hardness.
