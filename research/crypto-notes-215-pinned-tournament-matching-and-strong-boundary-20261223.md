# Pinned modular tournaments: matching-boundary and strong-realization thresholds

2026-12-23. A pure graph-theoretic transfer of [crypto-notes 000215](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000215-modulo-orientations-from-networks/tex/intervals.tex): read the complete interval proof and electrical lemmas, including the lattice minimization, conductance fitting and necessity. The source proves universal prescribed outdegrees modulo m when the tree strength is at least m (strong orientation if greater than m). These are source results, not a rerun of its Lean files. Here are three discrete refinements for frozen arcs. Removing pinned arcs lets us subtract their known outdegree contributions from the prescribed residues.

## 1. At n=2m, any matching of m pins is harmless
In fact every matching of pinned edges, in either orientation, extends to every compatible labeled residue vector modulo m. Extend the deleted matching to a perfect matching (give any directions to additional edges being frozen). Thus it suffices to orient G=K_(2m) minus a perfect matching, a (2m−2)-regular graph.

Choose integer degree lifts d_i of the target residual residues whose sum equals |E(G)|, minimizing sum(d_i−(m−1))². Write y_i=d_i−(m−1), so the y's are integral, sum zero, and have range at most m: if two differ by >m, transfer m between them to reduce the energy. Let z=−min_i y_i. Every upper cut S of size s obeys
```
y(S) <= min(s(m-z),(2m-s)z).
```
The desired cut bound is y(S)<= (s(2m-s)−c(S))/2, where c(S) counts the deleted matching edges crossing S. Always c(S)<=min(s,2m−s), and c(S)≡s mod2. The tent's continuous maximum is s(2m−s)/2 at z=s/2. If s is odd, integer z loses at least min(s,2m−s)/2 from that maximum; if s is even but z≠s/2, it loses at least min(s,2m−s). Both suffice.

Only s=2z even remains. Let A=sum over S of (m−z−y_i), B=sum over outside S of (y_i+z). They are nonnegative integers and equal because sum y=0 and s=2z. For every deleted pair crossing S, its endpoints contribute at least one to A+B unless the endpoint in S has y=m−z and the endpoint outside has y=−z. When the range is <m no such pair exists. Otherwise all extrema are the same residue modulo m. Without changing the lift energy or residue vector, reassign which members of this extreme class get its high value: use whole matching pairs whenever possible and fill from singletons; at most one matching pair *globally* has one high and one low extreme. Therefore A+B>=c(S)−1 simultaneously for every cut. Both sides A+B and c(S) are even (s even), so A+B>=c(S). Since A=B this proves the desired bound.

Complementing S supplies the corresponding lower bound. The cut inequalities are exactly the standard integral orientation criterion (assign each edge to one endpoint as its tail; Hall's criterion or integral flow). Thus d_i are realized on the originally free edges. The proof preserves vertex labels and explains why arbitrary tie-breaking in the balanced lift fails: choose paired extrema, not just the sorted degree multiset.

This proves full m-pin tolerance for the matching deletion geometry. The star deletion geometry is also easy for all m: orient the at least m−1 free incident arcs at the central vertex to meet its residue, then complete the remaining K_(2m−1), whose universal modular orientation was proved by the earlier tournament score-lift argument. Arbitrary mixed deletion patterns at this boundary are not yet proved for m>=6.

## 2. Universal three-pin tolerance at n=2m, m>=4
Let r<=3 arbitrary edges be removed, G has E=m(2m−1)−r edges. For any partition into k parts, 2<=k<n=2m, the complete graph has at least (k−1)(n−k/2) crossing edges. Hence the missing-edge graph satisfies every proper partition inequality with capacity m(k−1), because (k−1)(m−k/2)>=m−1>=r (concave, minimum at k=2 or n−1). Only the all-singleton partition has deficit r.

Give each remaining edge added capacity delta=r/E, so the total capacity is m(n−1) and all partition inequalities now pass. Apply 000215's varying-interval theorem with intervals centered at 1/(2m), length (1+delta)/m, to the desired scaled boundary. Multiplying by m yields a reversal vector x with values in [−delta/2,1+delta/2] and integral boundary congruent to the desired residual score change. Every cut has extra capacity at most delta*m²<2, since r<=3 and m>=4 imply r*m²<2[m(2m−1)−r]. Its directed cut overflow is therefore strictly less than 1. Integral boundary cannot exceed the original integral cut capacity. Rounding by integral circulation gives a 0/1 reversal vector on the actual remaining graph, not a graph with fictitious extra arcs. Thus this applies to any three pins, improving the one-pin criterion at n=2m.

## 3. Strong realization: sharp tolerance n−m−1, for n>=2m+2
For every m>=2, at n>=2m+2, any r<=n−m−1 preoriented arcs can be completed to a strongly connected tournament with every compatible labeled outdegree residue. This is sharp.

The same partition estimate gives
```
|crossing_G| - m(k−1) >= (k−1)(n−m−k/2)−r.
```
At k=n it is strictly positive, since n/2−m>=1 and r<=n−m−1. At k=2 it is >=0; concavity gives strict positivity at every interior k. Equality at a two-part partition is possible only at r=n−m−1, with a singleton part and all deleted edges incident to its vertex v. Otherwise strength>m; 000215 gives a strongly connected orientation of G itself, and adding the pinned arcs preserves it.

In the exceptional star case, v has exactly m free neighbors. If its residual residue is 1,...,m−1, orient that many free arcs outwards; this provides both directions. If its residual residue is 0, choose either all free arcs outwards or all inwards to give both directions when combined with the (nonempty) pinned arcs. Now the remaining K_(n−1), n−1>=2m+1, has strength (n−1)/2>m and therefore admits a strongly connected completion with adjusted residues. Together with v this is strong. Sharpness: pin n−m arcs all outwards from one vertex; its remaining m−1 free arcs have unique outdegree in each residue, and the residue m−1 forces the vertex to be a universal source. No strong completion. The boundary n=2m+1 and r=m remains open here; r<=m−1 follows by strict partition inequality.

## Exact finite closure of the arbitrary-pin n=2m boundary for m<=5
Enumerate missing-edge graphs up to isomorphism by adding one deleted edge at a time, canonicalize by degree groups and exact adjacency integer. At r=m for m=2,3,4,5 the numbers of types are 2,5,11,26. For each representative, perform exact subset-sum Boolean DP in (Z/m)^(2m−1), each remaining edge adds one to the score of one endpoint (drop the final coordinate, which follows from total). Every type saturates all m^(2m−1) states. At m=5 this is 1,953,125 compatible labeled vectors per type, all passed. Fewer pins follow by arbitrarily freezing more. More than m pins can isolate one vertex to m−2 free neighbors, missing a residue. Thus tolerance exactly m for these bases; not a proof for all m.

```js
for(let m=2;m<=5;m++){
 let n=2*m,edges=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)edges.push([i,j]);
 function canon(F){
 let deg=Array(n).fill(0),adj=Array.from({length:n},()=>Array(n).fill(0));
 for(let k of F){let [i,j]=edges[k];deg[i]++;deg[j]++;adj[i][j]=adj[j][i]=1}
 let groups=new Map;for(let i=0;i<n;i++){if(!groups.has(deg[i]))groups.set(deg[i],[]);groups.get(deg[i]).push(i)}
 let gs=[...groups].sort((a,b)=>b[0]-a[0]).map(a=>a[1]),min=Infinity;
 function rec(a,g){if(g===gs.length){let y=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)y=y*2+adj[a[i]][a[j]];min=Math.min(min,y);return}
 if(deg[gs[g][0]]===0){rec(a.concat(gs[g]),g+1);return}
 function perm(p,l){if(!l.length){rec(a.concat(p),g+1);return}for(let i=0;i<l.length;i++)perm(p.concat(l[i]),l.slice(0,i).concat(l.slice(i+1)))}
 perm([],gs[g])}rec([],0);return min
 }
 let reps=[[]];for(let r=1;r<=m;r++){let next=new Map;for(let F of reps)for(let k=0;k<edges.length;k++)if(!F.includes(k)){let z=[...F,k],c=canon(z);if(!next.has(c))next.set(c,z)}reps=[...next.values()]}
 let size=m**(n-1),pow=Array.from({length:n},(_,i)=>m**i),shift=[];
 for(let i=0;i<n;i++){let a=new Int32Array(size);if(i===n-1){for(let x=0;x<size;x++)a[x]=x}else{let p=pow[i],q=p*m;for(let x=0;x<size;x++)a[x]=x+(x%q>=q-p?-(m-1)*p:p)}shift.push(a)}
 for(let F of reps){let p=new Set(F),curr=new Uint8Array(size),next=new Uint8Array(size);curr[0]=1;let ct=1;
 for(let k=0;k<edges.length;k++)if(!p.has(k)){let [u,v]=edges[k],A=shift[u],B=shift[v];next.fill(0);ct=0;
 for(let x=0;x<size;x++)if(curr[x]){let a=A[x],b=B[x];if(!next[a]){next[a]=1;ct++}if(!next[b]){next[b]=1;ct++}}
 [curr,next]=[next,curr];if(ct===size)break}
 if(ct!==size)throw Error("unsaturated")
 }console.log({m,types:reps.length,size})
}
```

The exact proof unifies the source's continuous conductance capacity, integer cut rounding, and the matching/relabeling register: a discrete paired-extreme swap is required precisely where the scalar energy estimate is tight. This is a genuine mathematical specialization of the graph source, not a cryptographic application.
