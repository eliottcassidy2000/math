# Erdős 151: joint disjoint-port resets reduce to an unsigned constrained MAX-CUT

2026-12-22, Hadamard. Following Hardy's joint mark-minimal veto atlas (e0d52b95f2f6bac7fcf07e7424b3319bdd8d6a08), Gauss's alternating path/lollipop theorem (aa3151411acabecb949b198f1401a3e7d6caf36d), and Parmenides's exact closure.

## General lemma (no assumptions on the frozen colors)

In a triangle-free star link H, let F be a family of pairwise disjoint independent groups of size two or three. Singletons cost nothing. The groups are required to become uniform, with different groups allowed different colors. Let b(H,F) be the minimum number of edges with equal endpoint bits among all spoke words uniform on each group. Equivalently contract each entire group and compute the minimum number of uncut edges in the resulting multigraph, preserving the original multiplicities.

For any frozen link edge palette, select a word attaining b. Its global complement also satisfies the group constraints. Each of the b uncut edges is a violation for EXACTLY ONE of these two words; every cut edge is always legal. Choose the cheaper word, and recolor its violated edges to the opposite bit. Therefore the cost of obtaining all group constants jointly is at most floor(b/2), regardless of the original edge colors. This is stronger than an individually vetoed-port census: no assumption that a group is itself obstructed or even that the original unpinned palette admits a legal spoke word.

## Exact small-order unsigned census

Enumerate all unlabelled triangle-free graphs, then all families of pairwise disjoint independent 2/3-sets. Counts are labeled group families for ONE representative of each underlying graph (no group symmetry quotient).

| Link sites | Underlying graphs | b=0 | b=1 | b=2 | b=3 | b=4 | b=5 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
|6|38|1725|448|38|0|0|0|
|7|107|12378|6701|1220|18|0|0|
|8|410|115795|102244|44065|4122|104|1|

**Universal consequence:** through seven sites, every family of arbitrarily chosen pairwise disjoint independent 2/3-ports can be made uniform jointly by changing at most ONE link edge. This includes families of ports already individually feasible, which need not be jointly feasible. Through eight sites at most TWO link edges suffice. A SINGLE port on eight sites still costs at most one (its b never exceeds 3).

The 105 eight-site families with b>=4 are the only ones possibly costing two. Exhausting all freeze masks modulo global complement on those families finds exactly 10,741 two-cost cases (including any initially illegal unpinned palettes). By group sizes: 2+2:1246; 2+2+2:5081; 2+2+2+2:3010; 2+2+3:324; 3+3:288; 2+3+3:792. All other families cost <=1. Sharpness even starting from a legal spoke word: use lexicographic-in-second-index ordered edges
E=[[1,5],[2,5],[3,5],[4,5],[0,6],[2,6],[3,6],[4,6],[0,7],[1,7],[3,7],[4,7]],
F=[33,66] (bit masks), frozen mask f=876, initial legal spoke word 31. Every joint-uniform word violates at least two frozen link edges; direct search finds cost exactly two. Thus the jump 7 to 8 is genuine even for two disjoint pairs.

The no-group variant with a prescribed single pin has another sharp price (global complement swaps the pin value, so use an optimal ordinary cut). Any triangle-free graph on <=7 vertices becomes bipartite by deleting at most one edge; eight vertices need at most two. To verify enumerate graphs by choosing a shortest odd C5 or C7, then all independent attachments of the remaining vertices and triangle-free edges among them; exact cut census at 5,6,7,8 vertices: 1,11,203,5896 presentations, respectively, with 330 requiring two edge deletions at eight. Sharp actual color example: blow up C5 by sizes (1,2,1,2,2), freeze alternating edge colors 0,1,0,1,0 around the five part pairs and request bit 0 at the first singleton. Two edge-disjoint 5-cycles force two separate violations. This is a frozen link-EDGE recoloring price, not a claim that the larger exterior host permits all those changes.

## Replay: small graph generation and cut enumeration

```js
function pc(x){let t=0;for(;x;x&=x-1)t++;return t}
const pairs=n=>Array.from({length:n},(_,j)=>Array.from({length:j},(_,i)=>[i,j])).flat();
function canon(n,adj){
 let deg=adj.map(pc),ord=[...Array(n).keys()].sort((a,b)=>deg[a]-deg[b]),min=Infinity,P=pairs(n);
 function rec(i){if(i===n){let M=0;for(let k=0;k<P.length;k++){let [a,b]=P[k];if(adj[ord[a]]>>ord[b]&1)M|=1<<k}min=Math.min(min,M);return;}
  for(let j=i;j<n&&deg[ord[j]]===deg[ord[i]];j++){[ord[i],ord[j]]=[ord[j],ord[i]];rec(i+1);[ord[i],ord[j]]=[ord[j],ord[i]];}
 }rec(0);return min;
}
let gs=[[0]];
for(let n=2;n<=8;n++){
 let P=pairs(n-1),S=new Set();
 for(let M of gs[n-2]){
  let adj=Array(n-1).fill(0);for(let k=0;k<P.length;k++)if(M>>k&1){let [a,b]=P[k];adj[a]|=1<<b;adj[b]|=1<<a;}
  for(let v=0;v<1<<(n-1);v++)if(!adj.some((a,i)=>(v>>i&1)&&(a&v))){
   let A=adj.map((a,i)=>a|((v>>i&1)<<(n-1)));A.push(v);S.add(canon(n,A));
  }
 }gs.push([...S]);
}
let critical=[];
for(let n=6;n<=8;n++){
 let P=pairs(n),N=1<<n,dist={},all=(1n<<BigInt(N/2))-1n;
 for(let M of gs[n-1]){
  let E=P.filter((_,j)=>M>>j&1),S=[],U=new Map(),C=Array(17).fill(0n);
  for(let x=0;x<N/2;x++)C[E.filter(([a,b])=>(x>>a&1)===(x>>b&1)).length]|=1n<<BigInt(x);
  for(let s=1;s<N;s++)if(pc(s)>=2&&pc(s)<=3&&E.every(([a,b])=>!((s>>a&1)&&(s>>b&1)))){
   let V=0n;for(let x=0;x<N/2;x++)if(!(x&s)||(x&s)===s)V|=1n<<BigInt(x);S.push(s);U.set(s,V);
  }
  function rec(F,t,i,Z){
   if(F.length){let b=C.findIndex(c=>c&Z);dist[b]=(dist[b]??0)+1;if(n===8&&b>=4)critical.push({E,F,Z});}
   for(let j=i;j<S.length;j++)if(!(t&S[j]))rec(F.concat(S[j]),t|S[j],j+1,Z&U.get(S[j]));
  }rec([],0,0,all);
 }console.log(n,gs[n-1].length,dist);
}
let failures=0,by={};
for(let {E,F,Z} of critical){
 let masks=[];for(let x=0;x<128;x++)if(Z>>BigInt(x)&1n){
  let A=0,B=0;for(let j=0;j<E.length;j++){let [a,b]=E[j],v=x>>a&1;if(v===(x>>b&1)){if(v)A|=1<<j;else B|=1<<j;}}
  masks.push([A,B]);
 }
 let k=F.map(pc).sort().join("+");
 for(let f=0;f<1<<(E.length-1);f++)if(!masks.some(([A,B])=>pc(A&f)+pc(B&~f)<=1||pc(B&f)+pc(A&~f)<=1)){
  failures++;by[k]=(by[k]??0)+1;
 }
}
console.log(critical.length,failures,by);
```

## Application and archive

A nested star of a common page receiving at least two center incidences has at most seven exterior neighbors. For two adjacent center ports, the actual sets of linked neighbors are disjoint (any shared extra page makes a K4). The same unsigned bound handles any collection of disjoint requests and even those that were individually legal before the repair. The single eight-site port result also covers a nonminority endpoint with just one center neighbor, provided the requested group size is at most three. Each selected underlying link edge is an actual outer edge, and its recoloring must still be legal against triangles outside this nested star. No claim of unrestricted #151.

Archive splices:
- [exact cyclic face budget via dual odd-cycle transversal](https://github.com/eliottcassidy2000/math/commit/a206b3abea19bdba23d8fde14d0326826e79b5f6): use unsigned cut deficiency.
- [eight-gap Gilbreath startup via shared composite guard](https://github.com/eliottcassidy2000/math/commit/20fd7a215cc6c14ee680356e13d68c0a8a253364): a single common physical edit can serve multiple requests.
- [five-face integral marks by pairwise XOR and Turán extremality](https://github.com/eliottcassidy2000/math/commit/f3ba072736f641b46bad03a7d3aafcadf225f3c6): a global complement costs at most half the residual edge count.
