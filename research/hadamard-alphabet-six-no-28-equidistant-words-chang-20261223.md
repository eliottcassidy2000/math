# Pass193 — alphabet six: no 28-word near-affine-plane code
Independent math. Roots: residual triangular graph from pass191, Fano resolutions pass192, and three archived concepts: affine prime-power erasure directions, signed pinch ribbon square couplings, Clebsch missing-root completion.

Theorem: a six-symbol length-seven code in which every distinct pair agrees exactly once has at most 27 words.

If 28 existed, k=8. Singleton peeling at pass190 would complete to a full affine plane if even one singleton deficit exists. This is impossible by Bruck–Ryser, Theorem1 (https://doi.org/10.4153/CJM-1949-009-2), since 6 is not a sum of two integer squares. Hence all short deficits are 2. Pass191 gives four possible residual graphs, the triangular graph T8 and three Chang graphs. T8 also forces completion, so only Chang cases remain.

Each coordinate is one independent set of four residual symbols; the seven sets give a partition of all 28 vertices. For two short symbols from different coordinates, their residual Gram entry 0 means that their tuple occurs in exactly one PRESENT word. From pass192 every present word lies on exactly four short lines (since exactly three full lines). Thus each nonadjacent pair across different color classes must lie in some independent 4-set with four distinct colors. This elementary necessary condition fails for every seven-coloring of all three Chang graphs.

Exact replay, using the standard switch descriptions of Chang T8 variants (matching, 3+5 cycles, 8-cycle, as in the research article "Designs associated with maximum independent sets of a graph" and Brouwer's catalog https://aeb.win.tue.nl/drg/graphs/Chang.html). The following standalone JavaScript counts UNORDERED partitions exactly; all graphs' adjacency is constructed on the 28 two-subsets of {0,...,7}. No stochastic step:
```js
let E=[];for(let i=0;i<8;i++)for(let j=i+1;j<8;j++)E.push([i,j]);
let switches=[[[0,1],[2,3],[4,5],[6,7]],[[0,1],[1,2],[0,2],[3,4],[4,5],[5,6],[6,7],[3,7]],Array.from({length:8},(_,i)=>[i,(i+1)%8].sort((a,b)=>a-b))];
for(let S of switches){
 let s=new Set(S.map(x=>x.join()));
 let A=E.map((a,i)=>E.map((b,j)=>i!==j&&(a.some(x=>b.includes(x))!==(s.has(a.join())!==s.has(b.join())))));
 let sets=[];
 for(let i=0;i<28;i++)for(let j=i+1;j<28;j++)for(let k=j+1;k<28;k++)for(let l=k+1;l<28;l++)
 if(!A[i][j]&&!A[i][k]&&!A[i][l]&&!A[j][k]&&!A[j][l]&&!A[k][l]){
  let v=[i,j,k,l];sets.push({mask:v.reduce((s,x)=>s|(1<<x),0),v})
 }
 let by=Array.from({length:28},(_,i)=>sets.filter(m=>(m.mask>>i)&1));
 let colors=0,bad=0;
 function check(path){
  colors++;let col=Array(28);path.forEach((m,i)=>m.v.forEach(v=>col[v]=i));
  let good=Array.from({length:28},()=>Array(28).fill(false));
  for(let {v} of sets)if(new Set(v.map(i=>col[i])).size===4)
   for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)good[v[i]][v[j]]=true;
  for(let i=0;i<28;i++)for(let j=i+1;j<28;j++)
   if(!A[i][j]&&col[i]!==col[j]&&!good[i][j]){bad++;return}
 }
 function rec(rest,path){
  if(!rest){check(path);return}
  let opts=null;for(let i=0;i<28;i++)if((rest>>i)&1){
   let cur=by[i].filter(m=>(m.mask&rest)===m.mask);
   if(opts===null||cur.length<opts.length)opts=cur;
   if(!opts.length)break;
  }
  for(let m of opts)rec(rest^m.mask,[...path,m])
 }
 rec((1<<28)-1,[]);console.log(sets.length,colors,bad)
}
```
Outputs: 73,1088,1088; 65,240,240; 65,404,404. All 1732 colorings fail before exact-cover search. Since any larger code contains a 28-word subset, the upper bound follows. This is a finite theorem derived from classical graph classification and exact replay; no novelty claim relative to the full literature and no lower-bound construction yet. A generic graph coloring is not enough: the hard constraint is each named pair's actual four-shore witness.
