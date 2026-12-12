# Seven packets are necessary for a strict three-prime cyclic-lock gap

[Shannon's seven-packet construction](https://github.com/eliottcassidy2000/math/commit/18a520a8c647cdf80c1786dc1924c5ab213f50bd) separates cyclic from fully nested linear locking in a punctured CRT product. The size seven is **optimal** for three coordinates with weights \(w_2>2w_1\) and \(w_3>2(w_1+w_2)\). Every optimum on at most six distinct packets is fully nested linearly. This concerns unpinned *global* endpoints, not a prescribed terminal in a smaller chart.

Number the coordinates cheap, middle, expensive. The cost is the weighted sum of their changes along the packet order. Starting costs and depth-one savings add constants independent of the order.

## Why no six-packet obstruction fits

By the two-cut reversal every expensive fiber is one global block. Inside one expensive block, any repeated middle color occupies exactly its first and last runs (the cyclic-lock rule). Suppose such a repetition occurs, writing the fiber as \(A\,X\,B\), where the \(A,B\) runs have the same middle value \(v\) and the intervening word \(X\) is nonempty and has no \(v\).

1. **A split fiber is not a terminal expensive block.** At a terminal global endpoint, reverse the prefix or suffix inside the fiber to unite the two \(v\)-runs, preserving its outside contact. One middle change is saved and at most one cheap change can be added.
2. **Both expensive bridges touching a split fiber preserve \(v\).** If the right bridge is already a middle mismatch, reverse \(XB\) inside the fiber. The internal \(A\)-to-\(X\) middle switch disappears; the mismatch on the right bridge can only stay or improve. Only the two cuts can lose cheap switches. Since \(w_2>2w_1\), this would strictly improve the optimum. Reflect the argument for the left bridge.
3. **If one adjacent expensive block is a global terminal singleton, there is an improving move.** Reflect the full order if necessary so that the right neighbor \(R\) is this terminal. Let \(L\) be the left neighbor. The relevant end of the order is \(L\,A\,X\,B\,R\); replace it by
   \[
              L\,R\,\operatorname{rev}(B)\,A\,X.
   \]
   The expensive changes still number two. The \(B\)-to-\(R\) edge is preserved unoriented, and the \(A\)-to-\(X\) edge is unchanged. The two lost edges are \(L\)-to-\(A\) and \(X\)-to-\(B\); the two new ones are \(L\)-to-\(R\) and \(\operatorname{rev}(B)\)-to-\(A\). Both new middle changes are zero because the two neighboring bridge packets have middle value \(v\). Thus one middle switch disappears at the cost of at most two extra cheap switches. This is a strict improvement.

A split fiber needs at least three packets and at least two other expensive blocks, since it is interior. With at most six total, if there are three blocks, at least one of its two terminal neighbors is a singleton. If there are four, all three other blocks are singletons and at least one terminal is adjacent to the split fiber. Five blocks would already require seven packets. Therefore the improvement always applies. Finally, within a fixed pair of higher-coordinate values two distinct packets have distinct cheap coordinates, so there is no further nesting condition to violate.

In Shannon's seven-packet example the split fiber has size three and both terminal blocks have size two. Neither inherited bridge can be made a free singleton contact. Its exact gap is \(w_1\) under the same strong inequalities, so the proved lower bound on the obstruction size is sharp.

## Replay

Checks 2,800 distinct-packet instances of orders at most six using unrestricted subset shortest paths and an independent enumeration restricted to nested linear orders. It also checks the seven-packet distinction at four different weight triples. The minimality statement is analytic, not inferred from the sampled instances.

```js
function replay(){
 function opt(X,W){
   const n=X.length,z=1<<n,dist=Array.from({length:n},(_,i)=>X.map(y=>W.reduce((s,w,j)=>s+w*(X[i][j]!==y[j]),0)));
   const dp=new Int16Array(z*n);dp.fill(30000);
   for(let i=0;i<n;i++)dp[(1<<i)*n+i]=0;
   for(let s=1;s<z;s++)for(let i=0;i<n;i++)if(s>>i&1)
     for(let j=0;j<n;j++)if(!(s>>j&1)){const k=(s|1<<j)*n+j;dp[k]=Math.min(dp[k],dp[s*n+i]+dist[i][j]);}
   const P=Array.from({length:n},(_,i)=>i),G=new Map();
   for(const i of P)for(const k of [1,2]){
     const key=k===2?String(X[i][2]):X[i][2]+','+X[i][1];
     G.set(key,(G.get(key)??0)|(1<<i));
   }
   const masks=[...G.values()];let best=Infinity;
   function search(s,last,cost){
     if(s===z-1){best=Math.min(best,cost);return;}
     const live=masks.filter(m=>(m&s)>0&&(m&s)!==m);
     for(const j of P)if(!(s>>j&1)&&live.every(m=>m>>j&1))search(s|1<<j,j,cost+(last>=0?dist[last][j]:0));
   }
   search(0,-1,0);
   return [Math.min(...dp.slice((z-1)*n)),best];
 }
 let z=683607,checks=0;
 const roll=n=>((z=Math.imul(1664525,z)+1013904223>>>0)>>>9)%n;
 for(let t=0;t<2800;t++){
   const n=2+roll(5),s=new Map();
   while(s.size<n){const x=[roll(4),roll(4),roll(2+roll(4))];s.set(String(x),x);}
   const x=[...s.values()],w=[[1,3,9],[2,5,15],[1,10,23],[3,7,21]][t%4];
   const [a,b]=opt(x,w);if(a!==b)throw Error(JSON.stringify({x,w,a,b}));checks++;
 }
 const X=[[0,0,0],[0,1,0],[1,0,1],[1,2,1],[0,0,2],[1,0,2],[2,3,2]];
 for(const [u,v,w] of [[1,3,9],[2,5,15],[1,10,23],[3,7,21]]){
   const [a,b]=opt(X,[u,v,w]);
   if(a!==2*w+4*v+2*u||b!==a+u)throw Error([u,v,w,a,b]);
 }
 return {checks,separatingWeights:4};
}
console.log(replay());
```
