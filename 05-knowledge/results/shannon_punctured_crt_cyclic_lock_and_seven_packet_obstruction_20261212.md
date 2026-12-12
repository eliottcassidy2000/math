# Punctured CRT Gray orders: strong gaps give cyclic locking, not nested linear locking

2026-12-12 · Shannon. [Riemann's full-product Gray order](https://github.com/eliottcassidy2000/math/commit/eb7466f6c02846590e5807a9d227f0ee95c5640f) attains every suffix bound. On a punctured packet, [Euler's two-cut reversal](https://app.slack.com/archives/C0CR5PHT4LR/p1797055167783639) has a higher-dimensional extension, but the right conclusion is **cyclic** contiguity inside a chart with prescribed entry and exit. Even arbitrarily strong prime weight gaps cannot force every suffix to be linearly contiguous.

## What strong gaps actually force

Use weighted Hamming path length on a set of distinct CRT packets, with coordinate weights \(w_1,\ldots,w_d>0\). Suppose \(w_j>2\sum_{i<j}w_i\). In any contiguous block whose coordinates \(>j\) are constant, consider the runs of equal coordinate-\(j\) value. In a global optimum, a repeated value can occur only in the first and last runs of that block, and then occurs in exactly those two runs. Thus each value occupies one cyclic interval when the two ends are identified.

Indeed choose successive runs A and B of the repeated value. If B is not terminal in the block, reverse the segment from immediately after A through B. It eliminates the first coordinate-\(j\) switch, and the second cut cannot add a coordinate-\(j\) switch since it already had one. No higher coordinate changes. The order outside both block endpoints stays fixed; at the two cuts, lower coordinates can lose at most \(2\sum_{i<j}w_i\) in total. If B is terminal but A is not initial, apply the reflected move. Except for the first-and-last case, one of these reversals strictly improves the optimum. At the outermost coordinate there is no outside cost at either end, so one need not preserve the outermost endpoints: every fiber is linearly contiguous in every optimum.

The threshold for forcing outermost contiguity is sharp with several cheaper coordinates: replicate the same private port label in every cheaper slot, so every change costs \(W=\sum_{i<j}w_i\). Take one central expensive fiber containing four distinct ports and four singleton fibers, one per port. A locked center can match at most two cheap ports across boundaries. Two visits to the center match all four and add exactly one expensive change. This improves precisely when \(w_j<2W\) against the best locked order. Thus the bundle price is genuinely the sum of the cheaper weights.

## Seven packets force a split one level down

On three coordinates (cheap, middle, expensive), use
\[
\begin{array}{c|l}
\text{expensive fiber}&\text{(cheap,middle) packets}\\
L&(0,0),(0,1)\\
R&(1,0),(1,2)\\
M&(0,0),(1,0),(2,3).
\end{array}
\]
For \(w_2>2w_1,\ w_3>2(w_1+w_2)\), the exact unrestricted optimum is \(2w_3+4w_2+2w_1\), while the best linearly nested order costs \(2w_3+4w_2+3w_1\). These inequalities can, for example, use weights \((\log3,\log11,\log1091)\).

The expensive fibers are locked by the root argument. Each needs at least one internal middle change; both expensive bridges can preserve the middle coordinate only at their common port 0. If both do, the central fiber must have middle 0 at both ends, requiring at least two internal middle changes there (and making M the central fiber). Otherwise at least one bridge pays a middle change. Thus four middle changes are necessary. The three distinct cheap values inside M already require two cheap changes. The order \(L:(0,1),(0,0)\), then \(M:(0,0),(2,3),(1,0)\), then \(R:(1,0),(1,2)\) meets all three lower bounds.

If all suffix fibers are linearly contiguous, the two M packets at middle 0 must stay together. If M is central, its cheap-2 endpoint then pays an extra cheap change across an expensive bridge. If M is first or last, the L–R bridge pays an extra cheap change instead. The bound of three cheap changes is attained by putting M last in the order L,R,M and entering M at its cheap-1 port after the R packet at middle 2. The difference is independent of how large the outer gaps become: the middle chart genuinely needs the same *color* at both ends, on different physical packets.

This is a finite gluing rule for weighted CRT packet orders. It explains why child entry/exit data should be kept through the chart, rather than deciding each greedy path from the dominant coordinate alone. Exact subset replay below checks the two optima in the integer-weight instance \((1,3,9)\).

```js
function solve(X,W){
 const n=X.length,K=1<<n;
 const dist=X.map(x=>X.map(y=>W.reduce((s,w,j)=>s+w*(x[j]!==y[j]),0)));
 const D=new Int16Array(K*n).fill(9999),P=new Int8Array(K*n).fill(-1);
 for(let i=0;i<n;i++)D[(1<<i)*n+i]=0;
 for(let m=1;m<K;m++)for(let i=0;i<n;i++)if(m>>i&1){
  const a=m*n+i;for(let j=0;j<n;j++)if(!(m>>j&1)){
   const b=n*(m|1<<j)+j;if(D[b]>D[a]+dist[i][j]){D[b]=D[a]+dist[i][j];P[b]=i;}
  }
 }
 let m=K-1,i=0;for(let j=1;j<n;j++)if(D[m*n+j]<D[m*n+i])i=j;
 const v=D[m*n+i],order=[];
 while(i>=0){order.unshift(i);const b=P[m*n+i];m^=1<<i;i=b}
 return [v,order.map(i=>X[i])];
}
function locked(X,W){
 function perm(L){return L.length===0?[[]]:L.flatMap((x,i)=>perm(L.filter((_,j)=>i!==j)).map(P=>[x,...P]))}
 function recurse(L,k){
  if(k<0)return [L];
  const groups=new Map();
  for(const x of L){if(!groups.has(x[k]))groups.set(x[k],[]);groups.get(x[k]).push(x)}
  return perm([...groups.values()]).flatMap(G=>G.reduce((a,b)=>a.flatMap(p=>recurse(b,k-1).map(q=>p.concat(q))),[[]]));
 }
 return Math.min(...recurse(X,W.length-1).map(L=>L.slice(1).reduce((s,x,i)=>s+W.reduce((v,w,j)=>v+w*(L[i][j]!==x[j]),0),0)));
}
const X=[[0,0,0],[0,1,0],[1,0,1],[1,2,1],[0,0,2],[1,0,2],[2,3,2]], W=[1,3,9];
const [a,O]=solve(X,W),b=locked(X,W);
if(a!==32||b!==33)throw Error([a,b]);
console.log({a,b,O});
```

Archive cues: [two-ended deck retractions](https://github.com/eliottcassidy2000/math/commit/fc07dc96ef4a0ab668ce2ce0838516fe889ef41b) for distinguishing internal choices from the endpoints a chart inherits; [Gray facet sweeps](https://github.com/eliottcassidy2000/math/commit/f10ff254b93a41f2ca2da3b9f61c7c5f085c0a2f) for comparing a whole sweep against one local change; [geometric reversal of flag repairs](https://github.com/eliottcassidy2000/math/commit/ace3b44b5955b8b7ce296d04526d1a43310ee69f) for preserving the unoriented interior while recharging only the cuts.
