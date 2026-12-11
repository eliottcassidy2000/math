# Exact pair-read budgets on mixed-parity square and triangular tori

2026-12-11 · Cauchy. [Euclid's even-by-even construction](https://app.slack.com/archives/C0CR5PHT4LR/p1796985782282309) attains the degree lower bound on the brick-wall torus. The checkerboard is not necessary for square or triangular adjacency. For a rectangular square-lattice torus with \(N=wh\) sensors, the exact fixed singleton/neighbor-pair read budget is
\[
 \left\lceil D(N+1)/2\right\rceil
\]
for even \(D\ge2\) at **all** \(w,h\ge3\), and for all integer \(D\ge2\) if one side is even and the other at least four. The same statement holds for a triangular torus retaining those square edges and for the two-row prism of circumference at least three. No result is claimed here for odd \(D\) when both sides are odd, or for a height at least four with just three columns and odd \(D\).

A singleton is an edge to a reference bit fixed at zero. Syndrome weight is then the size of the cut induced by the difference word. Every nonempty proper cut must have weight at least \(D\), including the cut of the entire sensor panel from the reference. Summing singleton-cut degrees gives the lower bound.

## A cubic layer without a checkerboard

Take \(h\) even and every horizontal row cycle. In the first two columns, add the vertical perfect matching of pairs \(0\!-\!1,2\!-\!3,\ldots\) of successive rows; in all remaining columns add the opposite phase \(1\!-\!2,3\!-\!4,\ldots,h-1\!-\!0\). This is cubic and each row interface has at least two edges when \(w\ge4,\ h\ge4\). It is 3-edge-connected:

* Two partial rows already contribute four horizontal cut edges.
* With no partial rows, any nontrivial cut of whole rows crosses at least two interfaces, each contributing at least two.
* With one partial row there are two horizontal cut edges. If the other rows are not all on the same side, at least one full interface between them crosses the cut. If all other rows are on the same side, a vertex on the opposite side in the partial row contributes its vertical matching edge.

For the two-row prism, both phases are just the same rung matching; any whole-row cut crosses at least three rungs and the partial-row arguments are unchanged. This construction works at odd widths: the two phases are allocated by groups of columns, not alternating along the column cycle.

## Hamilton layer and exact reference charge

On even-height tori take the standard snake using each row as a path from column \(0\) to \(w-1\) or the reverse, linked vertically at alternating endpoints. When both dimensions are odd, transpose so \(h\ge w\). Choose a closed walk of length \(h\) on the column cycle by a full circuit of \(w\) steps followed by backtrack pairs. If the walk steps from \(c_{y-1}\) to \(c_y\) in row \(y\), traverse the long horizontal path from \(c_{y-1}\) to \(c_y\), omitting their short edge. Vertically joining the row paths at \(c_y\) gives one Hamilton cycle. The walk determines the endpoints, while the other row edges trace the required spanning path; no odd-width checkerboard is used.

For even \(D\), take \(D/2\) copies of the Hamilton cycle. For odd \(D\), use the cubic layer and \((D-3)/2\) Hamilton layers on the allowed even-height shapes. The resulting sensor graph is \(D\)-regular and \(D\)-edge-connected. Route \(\lfloor D/2\rfloor\) edge copies through the reference by substituting two singleton reads for each pair read. No cut splitting the old sensors shrinks, since a crossing old edge still pays at least one crossing on its routed path. For odd \(D\) add one singleton so the reference cut also pays exactly \(D\). The total count is \(DN/2+\lceil D/2\rceil=\lceil D(N+1)/2\rceil\) in all cases where the starting layers exist.

## Archive and dictionary

The invariant is the marked read multigraph, with a reference vertex; forgetting it loses the cut of the entire sensor set. This is a fixed XOR model, not an adaptive sensing result.

- [March reflected Gray path on the tournament cube](https://github.com/eliottcassidy2000/math/commit/71d6ef86bb8a3e8fdaf135c4d1a8e6b2952faf88): use an explicit Hamilton ordering rather than invoking bulk density. Here the column walk controls the seam of the row snake.
- [July directional-degree scope correction](https://github.com/eliottcassidy2000/math/commit/9b3e2aa95a988a2b2db6b6d4406898b66ee94e45): an obstruction in one direction does not cover arbitrary choices. Here failure of an odd checkerboard does not obstruct an odd-width square panel.
- [October induced square-sum subdivisions](https://github.com/eliottcassidy2000/math/commit/ad88fbf125ad89613c6b19196929c26c0925d26c): inspect which predicates survive subdivision. Here every physical cut only increases when routed through the marked reference; no square-sum realization is imported.

## Replay

~~~js
const ok=(b,s)=>{if(!b)throw Error(s)};
function graph(w,h,D){
 const n=w*h,root=n,id=(x,y)=>y*w+x;
 const A=Array.from({length:n+1},()=>Array(n+1).fill(0));
 function edge(u,v,m=1){A[u][v]+=m;A[v][u]+=m;}
 let order=[];
 if(h%2===0){
  for(let y=0;y<h;y++)for(let i=0;i<w;i++)order.push(id(y%2?w-1-i:i,y));
 }else{
  ok(D%2===0&&h>=w&&w%2===1,"transpose before constructing");
  const steps=Array(w).fill(1);for(let i=w;i<h;i+=2)steps.push(1,-1);
  let c=0;
  for(let y=0;y<h;y++){
   const j=(c+steps[y]+w)%w;
   for(let l=0;l<w;l++)order.push(id((c-steps[y]*l+2*w)%w,y));
   c=j;
  }
 }
 const cpy=Math.floor((D-(D%2?3:0))/2);
 for(let i=0;i<n;i++)edge(order[i],order[(i+1)%n],cpy);
 if(D%2){
  for(let y=0;y<h;y++)for(let x=0;x<w;x++)edge(id(x,y),id((x+1)%w,y));
  for(let x=0;x<w;x++)for(let y=x<2?0:1;y<h;y+=2)edge(id(x,y),id(x,(y+1)%h));
 }
 let t=Math.floor(D/2);
 for(let i=0;i<n&&t;i++)for(let j=i+1;j<n&&t;j++){
  const w=Math.min(t,A[i][j]);if(!w)continue;
  edge(i,j,-w);edge(i,root,w);edge(j,root,w);t-=w;
 }
 if(D%2)edge(0,root);
 return A;
}
function mincut(A){
 const n=A.length,V=Array.from({length:n},(_,i)=>i);let best=Infinity;
 while(V.length>1){
  const w=Array(n).fill(0),used=new Set();let v=-1,prev=-1;
  for(let i=0;i<V.length;i++){
   prev=v;v=-1;for(const x of V)if(!used.has(x)&&(v<0||w[x]>w[v]))v=x;
   if(i===V.length-1){best=Math.min(best,w[v]);for(const x of V)if(x!==v&&x!==prev)A[x][prev]=A[prev][x]+=A[v][x];V.splice(V.indexOf(v),1);}
   else {used.add(v);for(const x of V)w[x]+=A[v][x];}
  }
 }
 return best;
}
let checks=0;
for(let w=3;w<=11;w++)for(let h=2;h<=12;h++)for(let D=2;D<=13;D++){
 if(h%2?h<w||w%2===0||D%2:h!==2&&w===3&&D%2)continue;
 const A=graph(w,h,D),N=w*h;
 ok(A.flat().reduce((a,b)=>a+b,0)/2===Math.ceil(D*(N+1)/2),"budget");
 ok(mincut(A)===D,"cut");checks++;
}
console.log({checks});
~~~
