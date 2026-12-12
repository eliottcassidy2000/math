# Erdős #1033 and #600: one incidence identity, two different extremal scales

**Status:** elementary identities, a construction comparison, and a sparse one-level edit test are proved below. The sharp universal lower bound asserted by the [#1033 packet](https://github.com/1337isnot1337/solved-conjectures/blob/4480a4d4a64d9e7940429b6200fd5cc80c02d958/results/erdos-1033-triangle-degree-sums/PROOF.md) uses independent finite proof obligations which are not replayed here. Its published upper construction and scalar enclosures are the inputs for the near-extremal comparison below. Neither asymptotic question in [#600](https://www.erdosproblems.com/600) is resolved.

## 1. Triangle degree sum is total book load with two explicit losses

Write b(e) for the number of triangles on edge e. For a triangle T write D(T) for the sum of its three vertex degrees, and N_j(T) for the number of vertices seeing exactly j vertices of T, counting all vertices including T itself. Then
```
D(T) = n + sum_(e in T) b(e) - N_0(T) - N_3(T).
sum_T (D(T)-n) = sum_e b(e)^2 - sum_T N_0(T) - 4*k_4(G).
```
Indeed a vertex with j neighbors in T pays j on the degree side and binom(j,2) in the book sum. Their difference at j=0,1,2,3 is 0,1,1,0. Sum over triangles and count each edge e exactly b(e) times. Each K4 is counted four times in the last term. This also gives the book size-biased mean read: the average over triangles of D(T) is at most n+3 sum(b²)/sum(b), provided a triangle exists.

In particular any #1033 lower bound H guarantees max b ≥ (H−n)/3, and a cap k gives D(T) ≤ n+3k for every triangle. The multiplier 3 is sharp: K_(t,t,t) has n=3t, D=6t and b=t. More importantly, bounded booksize k controls only the **sum minus losses**; the reverse direction cannot follow from triangle degree sums, even above Mantel and even if every edge has a page.

## 2. Keep the #1033 degrees and change the largest book by a linear amount

Use the pinned [four-class optimizer packet](https://github.com/1337isnot1337/solved-conjectures/blob/4480a4d4a64d9e7940429b6200fd5cc80c02d958/results/erdos-1033-triangle-degree-sums/extremizers.md) and [its parameter enclosures](https://github.com/1337isnot1337/solved-conjectures/blob/4480a4d4a64d9e7940429b6200fd5cc80c02d958/results/erdos-1033-triangle-degree-sums/check.py). Write the class sizes as a,p,x,w times n. The packet's construction has complete pairs AP, AW, PX, biregular pair AX of density theta, and a degree-c*n regular graph on W. Other pairs are empty. Set t=a+c, D=y−2t. The limiting vertex degrees in units of n are D,t+s,t−s,t. Its only possible triangle types are APX, AWW, WWW, with degree sums y,y,3t, respectively, and 3t<y. A and W are completely joined, so every W edge lies in a triangle, and every AW edge does too if the W degree is positive. AP/PX/AX are all covered once AX has positive degree on both sides. Thus both variants are admissible for the edge-coverage condition used in #600.

The normalized book count for AP, PX, AX, AW is respectively theta*x, theta*a, p, c. For WW the count is a plus the internal W codegree. The parameter bounds give x,p,c<a, 0<theta<1 and 0<2c<w. Two constructions with the *same* two AX degree lists and the same W degree d therefore split:
- On W choose a d-regular bipartite circulant between equal halves. Every W edge has zero internal codegree. The maximum book is exactly |A| for large n.
- On W choose the degree-d undirected circulant with radius d/2. An adjacent pair has d−2 common internal neighbors and no pair has more than d−1. The maximum book is |A|+d+O(1).

For explicit rounding take sizes within O(1) of the target with |W| even, take the consecutive-run AX construction from the pinned proof (row degrees constant and column degrees within one), and use an even d=cn+O(1) with enough positive slack, for example the largest even integer at most cn+100 as in that proof. If adjusting |W| by one to make it even, choose a larger fixed slack if necessary: all rounding contributes O(n) edges whereas each fixed increment in d contributes |W|/2. Both versions then have >n²/4 edges. Their labeled degree lists and edge counts are identical; their exact highest triangle degree sums agree for all sufficiently large n since APX and AWW maxima agree, and WWW has a fixed linear gap below them. They both have highest triangle degree sum yn+O(1), but max b/n tends to **a≈.42728** versus **a+c≈.46562**, a gap of **c≈.03834**. This compares the upper constructions; calling them global asymptotic minimizers uses the separate #1033 lower-bound packet.

Graphon variant follows by the same arithmetic using the 0/1 interval circulant on the W-circle and the regular bipartite W choice from the optimizer note. Merely varying the W block was already noted upstream; the new calculation here is its exact booksize effect while preserving the finite degree data.

## 3. An actual sparse #600 test: controlling saturated edges

Let G have 1≤b(e)≤k with k≥2, let S be its edges with b(e)=k, and let L be the minimum edge deletions needed to reach 1≤b(e)≤k−1 on all surviving edges (allow empty). Then
```
|S|/(2k+1) ≤ L ≤ (2k+1)|S|.
```
For the lower bound, each saturated edge either is deleted or shares an original triangle with a deleted edge. Any one deleted edge can account for itself and at most 2k other edges through its original pages. For the upper bound, delete all of S and then discard unsupported edges. Each discarded unsupported edge belonged to an original triangle containing an edge of S, and each such triangle has at most two other edges. Discarding a now-unsupported edge destroys no surviving triangle, so no cascade beyond this pass is needed. In particular, a proof that a #600 cap-k extremizer has o(|E|) saturated edges would prove the ratio limit at that step. The converse for *subgraphs of a specified extremizer* does not follow from the ratio alone.

At the first step, k=2, there is an exact selector version. Build the subcubic graph H on the triangles of G, joining triangles that share an edge. The maximum edge count retained at cap 1 is three times the largest independent S' in H for which no unselected degree-three vertex has all three neighbors in S'. Necessity: such a vertex would be a ghost triangle, whose edges are all supplied by selected triangles. Sufficiency: take the union of the selected triangles; any extra triangle would have to receive its three edges from distinct selected neighbors, as two distinct triangles share at most one edge. On the octahedron H=Q3; any three independent vertices are on one side of its parity bipartition (each vertex has just one opposite-side nonneighbor). Such a triple surrounds a vertex on the other side. Two are feasible, so 6 of 12 edges is exact. Independence without the ghost condition would give a false answer.

## Replay

Exact JS checks for all labeled graphs on 1 through 6 vertices and a two-wing integer fixture. The general proofs are the counts and constructions above, not the enumeration.

```js
function check(ok){if(!ok)throw Error("check failed");}
function stat(n,edges){
 const A=Array.from({length:n},()=>new Uint8Array(n)),d=Array(n).fill(0);
 for(const [u,v] of edges){A[u][v]=A[v][u]=1;d[u]++;d[v]++;}
 const books=edges.map(([u,v])=>d.reduce((s,_,w)=>s+A[u][w]*A[v][w],0));
 let T=0,total=0,N0=0,N3=0,peak=0;
 for(let u=0;u<n;u++)for(let v=u+1;v<n;v++)if(A[u][v])for(let w=v+1;w<n;w++)if(A[u][w]&&A[v][w]){
   T++;let z=[0,0,0,0];for(let i=0;i<n;i++)z[A[u][i]+A[v][i]+A[w][i]]++;
   let D=d[u]+d[v]+d[w];peak=Math.max(peak,D);let bs=0;
   for(let i=0;i<n;i++)bs+=A[u][i]*A[v][i]+A[v][i]*A[w][i]+A[w][i]*A[u][i];
   check(D===n+bs-z[0]-z[3]);total+=D-n;N0+=z[0];N3+=z[3];
 }
 check(total===books.reduce((s,x)=>s+x*x,0)-N0-N3);
 return {T,peak,d,books};
}
let graphs=0,labels=0;
for(let n=1;n<=6;n++){
 const pairs=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)pairs.push([i,j]);
 for(let m=0;m<2**pairs.length;m++){const {T}=stat(n,pairs.filter((_,i)=>m>>i&1));graphs++;labels+=T;}
}
function wing(A,P,X,W,shift,degree,ring){
 const edges=[], a=0,p=A,x=A+P,w=A+P+X;
 const join=(i,m,j,n)=>{for(let u=i;u<i+m;u++)for(let v=j;v<j+n;v++)edges.push([u,v]);};
 join(a,A,p,P);join(a,A,w,W);join(p,P,x,X);
 for(let i=0;i<A;i++)for(let j=0;j<shift;j++)edges.push([i,x+(i*shift+j)%X]);
 if(ring){for(let i=0;i<W;i++)for(let j=1;j<=degree/2;j++)edges.push([w+i,w+(i+j)%W]);}
 else{for(let i=0;i<W/2;i++)for(let j=0;j<degree;j++)edges.push([w+i,w+W/2+(i+j)%(W/2)]);}
 const result=stat(A+P+X+W,edges);check(result.books.every(b=>b>0));
 return {m:edges.length,peak:result.peak,b:Math.max(...result.books),d:result.d};
}
const f=wing(42,26,8,24,3,6,false),g=wing(42,26,8,24,3,6,true);
check(f.m===2506&&f.m===g.m&&f.peak===149&&f.peak===g.peak&&f.b===42&&g.b===46&&f.d.every((v,i)=>v===g.d[i]));
console.log({graphs,triangleChecks:labels,pairedFixture:[f.m,f.peak,f.b,g.b]});
```

Output: 33,867 graphs, 83,233 triangle checks; fixture edge count 2,506, common maximum triangle degree sum 149, largest books 42 and 46.
