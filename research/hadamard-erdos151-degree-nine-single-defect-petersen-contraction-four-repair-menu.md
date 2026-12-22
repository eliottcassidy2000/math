# Erdős 151: single-defect localization and degree-nine link repair menu

2026-12-22. Extends the disjoint-port constrained-cut method (bcde611a50ef8a6bf40e5a7e2fff1e4a1b02ab13) from nested links to actual full degree-nine stars.

**Theorem.** Every triangle-free graph H on at most nine vertices with maximum degree four has an edge bipartization set of size at most two. Moreover, if a frozen edge-coloring of H admits no legal spoke word (each edge forbids both endpoints receiving its frozen color), then at least FOUR distinct actual edges are individually sufficient to repair the frozen link. That is, each of these edges can be reversed to allow some spoke word, without changing any other link edge.

Consequently in a vertex-minimal K4-free degree-nine/page-four NAE obstruction, deleting any vertex and extending the remaining palette yields a palette with exactly ONE bad triangle containing that vertex, and at least four choices of the named opposite edge of this single defect. In particular a vertex whose link has at most three opposite edges lying in another triangle is reducible (choose a repair edge with no exterior triangle). This is a local reduction and localization theorem, not proof unrestricted #151.

## Proof

If H is bipartite it admits a proper spoke word for every palette. In general, select a cut with b uncut edges. The two complementary cut words have a total of exactly b violations. If b<=1 one is legal. If b=2 and the palette is hostile (no legal word), both words have precisely one violation, one on each of the two uncut edges. Thus every edge in the UNION of all minimum uncut masks is individually repairable by reversing it. Moreover each such cut word yields exactly one monochromatic triangle in the full original graph, with no need yet to recolor the exterior.

Pad with isolates to nine sites. A shortest odd cycle is induced and has length 5,7,or9. Fix it as the initial q vertices of the graph. Enumerate all independent neighbor sets into this cycle for every new vertex, and all edges among the remaining n-q vertices, rejecting degree>4 and triangles. This covers every nonbipartite H up to relabeling. After duplicate elimination on the actual labeled mask, 234,220 presentations remain. Their minimum uncut b and size of intersection I of all minimum uncut masks:

| b | I | presentations |
|---:|---:|---:|
|1|0|122604|
|1|1|65452|
|2|0|45804|
|2|2|360|

No b>=3. The size of the UNION U of minimum uncut masks at b=2 has possible values 2,4,5,6,7,8,9,10,11,12; never three. The 360 presentations with U=2 are all the same graph, the **Petersen graph with one edge contracted**. Check: degree sequence is (4,3,3,3,3,3,3,3,3); split the unique degree-four vertex into two joined vertices and distribute its four neighbors in the three possible 2+2 splits. Exactly one split gives a cubic graph of girth at least five, hence the 10-vertex degree-three diameter-two Moore graph (Petersen). The two unique uncut edges are disjoint.

Therefore all nonexceptional hostile links already give at least four distinct named single defects. For the exceptional graph, directly enumerate all 2^14 edge palettes of the representative below, and test the 512 spoke words by integer bitsets. Exactly 708 hostile palettes. The number of individually repairable edges is 6,7,8,9,10 with counts respectively 44,144,200,192,128. This upgrades its two minimum-cut candidates to at least six actual ones.

Petersen contraction representative:
E=[[0,1],[1,2],[2,3],[3,4],[4,0],[6,0],[6,2],[7,0],[7,3],[8,1],[8,4],[5,6],[5,7],[5,8]].
Unique cut-complement pair of uncut edges: [2,3] and [5,8]. This is the precise micro-to-macro cutoff in this marked repair model: losing the second local cut direction occurs only when splitting a single site recreates the cubic Petersen Moore graph. It is not a numerical analogy.

## Exact replay

Use two 32-bit words for 36 possible edges on nine vertices. This enumerates all degree-four maximum triangle-free completions of each prescribed chordless odd cycle; all bipartite cases extend trivially. It also tests the Petersen split.

```js
function pc(x){x=x-((x>>>1)&0x55555555);x=(x&0x33333333)+((x>>>2)&0x33333333);return (((x+(x>>>4))&0x0f0f0f0f)*0x01010101)>>>24}
const n=9,P=Array.from({length:n},(_,j)=>Array.from({length:j},(_,i)=>[i,j])).flat();
const cuts=Array.from({length:1<<(n-1)},(_,s)=>{let l=0,h=0;for(let k=0;k<P.length;k++){let [a,b]=P[k];if((s>>a&1)===(s>>b&1)){if(k<32)l|=1<<k;else h|=1<<(k-32)}}return[l,h]});
let seen=new Set(),hist={},unions={},unique=0;
function split(E,d){
 let v=d.indexOf(4),N=E.filter(e=>e.includes(v)).map(e=>e[0]===v?e[1]:e[0]),num=0;
 if(d.filter(x=>x===4).length!==1||d.filter(x=>x===3).length!==8)throw Error("degrees");
 for(let i=1;i<4;i++){let S=new Set([N[0],N[i]]),F=E.map(([a,b])=>a===v&&S.has(b)?[9,b]:b===v&&S.has(a)?[a,9]:[a,b]);F.push([v,9]);
 let A=Array.from({length:10},()=>new Set());for(let [a,b] of F){A[a].add(b);A[b].add(a)}
 if(A.every((a,i)=>A.every((b,j)=>i===j||[...a].filter(x=>b.has(x)).length<=1))&&F.every(([a,b])=>![...A[a]].some(x=>A[b].has(x)))&&A.every(a=>a.size===3))num++;
 }if(num!==1)throw Error("Petersen split");
}
for(let q of [5,7,9]){
 let base=Array.from({length:q},(_,i)=>[i,(i+1)%q]),masks=[];
 for(let m=0;m<1<<q;m++)if(base.every(([a,b])=>!((m>>a&1)&&(m>>b&1))))masks.push(m);
 let out=n-q,op=[];for(let i=0;i<out;i++)for(let j=i+1;j<out;j++)op.push([i,j]);
 function dfs(groups,D){
  if(groups.length<out){for(let m of masks){let d=D.map((v,j)=>v+(m>>j&1));if(d.every(v=>v<=4))dfs(groups.concat(m),d)}return;}
  for(let m=0;m<1<<op.length;m++){
   let valid=true,ds=groups.map(pc),adj=Array(out).fill(0);
   for(let j=0;j<op.length;j++)if(m>>j&1){let [a,b]=op[j];if(groups[a]&groups[b]||++ds[a]>4||++ds[b]>4){valid=false;break}adj[a]|=1<<b;adj[b]|=1<<a;}
   if(!valid||adj.some((a,i)=>adj.some((b,j)=>i!==j&&(a>>j&1)&&(a&b))))continue;
   let E=base.slice();for(let i=0;i<out;i++)for(let j=0;j<q;j++)if(groups[i]>>j&1)E.push([q+i,j]);
   for(let j=0;j<op.length;j++)if(m>>j&1)E.push(op[j].map(i=>q+i));
   let l=0,h=0;for(let [a,b] of E){let k=Math.max(a,b)*(Math.max(a,b)-1)/2+Math.min(a,b);if(k<32)l|=1<<k;else h|=1<<(k-32)}
   let key=h+":"+l;if(seen.has(key))continue;seen.add(key);
   let best=99,I=[0,0],U=[0,0];
   for(let [a,b] of cuts){let x=l&a,y=h&b,d=pc(x)+pc(y);if(d>best)continue;if(d<best){best=d;I=[x,y];U=[x,y]}else{I[0]&=x;I[1]&=y;U[0]|=x;U[1]|=y}}
   let k=best+":"+(pc(I[0])+pc(I[1]));hist[k]=(hist[k]??0)+1;
   if(best>2)throw Error("cut");
   if(best===2){let u=pc(U[0])+pc(U[1]);unions[u]=(unions[u]??0)+1;if(u<4){if(u!==2)throw Error("three");let d=Array(n).fill(0);for(let [a,b] of E){d[a]++;d[b]++}split(E,d);unique++;}}
  }
 }dfs([],Array(q).fill(2));
}
console.log(seen.size,hist,unions,unique);
const E=[[0,1],[1,2],[2,3],[3,4],[4,0],[6,0],[6,2],[7,0],[7,3],[8,1],[8,4],[5,6],[5,7],[5,8]];
const N=512,ALL=(1n<<512n)-1n,B=Array.from({length:N},(_,x)=>1n<<BigInt(x));
let L=E.map(([a,b])=>[0,1].map(c=>{let M=ALL;for(let x=0;x<N;x++)if((x>>a&1)===c&&(x>>b&1)===c)M^=B[x];return M})),bad=0,dist={};
for(let f=0;f<1<<14;f++){let M=L.map((e,i)=>e[f>>i&1]);if(M.reduce((a,b)=>a&b,ALL))continue;bad++;let d=M.filter((_,i)=>M.reduce((a,b,j)=>i===j?a:a&b,ALL)).length;dist[d]=(dist[d]??0)+1;}
console.log(bad,dist);
```

## Archive links and next physical step

- [Petersen matching and independence polynomial](https://github.com/eliottcassidy2000/math/commit/555061aa5ed7941c68950ad9bfab58387bfb88cf).
- [signed circular overlapping transport](https://github.com/eliottcassidy2000/math/commit/e653de877834ff35d864921f7b89334854130ae2).
- [near-Heawood book obstruction](https://github.com/eliottcassidy2000/math/commit/923eb01b051a6207e4af8d2c780da8ad92a0be88).

Next, jointly read the exterior guard neighborhoods of the four or more candidate defect edges. A single frozen outer veto is not enough to prove extension failure; all the candidate edits must be guarded in the same physical graph, at degree nine. Do not confuse a single-defect palette with a zero-defect solution.
