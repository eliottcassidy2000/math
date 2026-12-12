# All mixed loose cycles of even length have no-slack charts

For [Erdős #19](https://conjectures.io/problems/erdos19-erdos-19), every loose cycle of **even length** \(k\ge4\), with arbitrary edge sizes \(r_i\ge3\), admits a neighbor-credit chart using exactly \(\sum_i(r_i-1)\) consecutive labels. With an even edge size, use [Riemann's wrap](https://github.com/eliottcassidy2000/math/commit/df8582fd6e00b93def577afdd2d38c0f3b82f98b). Here is an all-order construction for all odd sizes, using the [weakly nested slot rule](https://github.com/eliottcassidy2000/math/commit/10b1882e38593ea43ba3d26eb8535dcbf949efb2) and [component budget](https://github.com/eliottcassidy2000/math/commit/6f6eb603b825600f1b9b9331a0e730e770bbfb3f).

## Two colors, two slots, arbitrarily many independent directions

Start with \(k\) triples on \(N=2k\) labels. Put
\[
\begin{aligned}
 E_0&=\{N-3,2,1\},\\
 E_i&=\{i+1,i+2,N-3-i\} &&(1\le i\le k-3),\\
 E_{k-2}&=\{k-1,0,N-2\},\\
 E_{k-1}&=\{0,N-3,N-1\}.
\end{aligned}
\]
The sockets are \(N-3,2,3,\ldots,k-1,0\) in cyclic order. All remaining labels are private and distinct: the middle private labels run through \([k,N-4]\), with the three extra private labels \(1,N-2,N-1\). Use color \(N-2\) on even edges and \(N-1\) on odd edges. They alternate even across the wrap.

For an odd middle \(i\), pair \(i+2\) with the private label, and borrow the reflected mate \(N-2-i\) of \(i+1\) from the preceding edge. At \(i=1\), this mate is the socket \(N-3\) in \(E_0\). For an even middle \(i\), pair \(i+1\) with the private label, and borrow the mate \(N-4-i\) of \(i+2\) from the following edge. Edge 0 pairs \(1\) with \(N-3\) and borrows the mate \(N-4\) of \(2\) from \(E_1\). Edge \(k-2\) fixes \(k-1\) and pairs \(0\) with \(N-2\); edge \(k-1\) pairs \(0\) with \(N-1\) and borrows the mate \(2\) of \(N-3\) from \(E_0\). In each borrowing, the two labels occur together in the borrowing source, which forbids the conflicting ordinary pair by linearity.

The outer gap pair \((0,N)\) has color \(N-1\) and shifts every required pair by twice its growth. The gap pair \((1,N-2)\) has color \(N-2\). Its exterior consists exactly of the partner-graph component \(N-2\,--\,0\,--\,N-1\), one label on the left and two on the right. All other pairs are interior. Therefore this second slot also shifts every required pair by twice its growth. These are the only two slots needed. All even edges share the inner slot, all odd edges the outer slot. Order coincident openings inside each group by the edge label and order the corresponding closings in reverse. The weak nesting proof then lets \(E_i\) grow independently by \(r_i-3\), keeping every adjacent color gap equal to one.

This covers all even-length mixed cycles, not just hexagons. The remaining mixed loose-cycle case is **odd length at least seven with all edge sizes odd**, following the triangle and pentagon charts. Disjoint unions pack with ordinary endpoint-sum pairs as usual. This is a restricted constructive result, not the full EFL problem.

## Exact replay

```javascript
console.log((function(){
function evenSeed(k){
 if(k<4||k%2)throw Error("even k>=4");
 const N=2*k,E=[[N-3,2,1]];
 for(let i=1;i<=k-3;i++)E.push([i+1,i+2,N-3-i]);
 E.push([k-1,0,N-2],[0,N-3,N-1]);
 return [E,E.map((_,i)=>N-2+(i%2)),E.map((_,i)=>i%2?[0,N]:[1,N-2])];
}
const S=Array.from({length:12},(_,i)=>evenSeed(4+2*i));
function check(E,C,n){
 const k=E.length,U=Array.from({length:n},(_,i)=>new Set([i]));
 for(const e of E)for(const x of e)for(const y of e)U[x].add(y);
 if(new Set(E.flat()).size!==n)throw Error("coverage");
 for(let i=0;i<k;i++){
  if(new Set(E[i]).size!==E[i].length||E[i].some(x=>x<0||x>=n||!U[x].has(C[i]-x)))throw Error("reflection");
  let ports=[];
  for(let j=0;j<k;j++)if(j!==i){
   const meets=E[i].filter(x=>E[j].includes(x));
   const adj=j===(i+1)%k||i===(j+1)%k;
   if(meets.length!==+adj)throw Error("incidence");
   if(adj){ports.push(meets[0]);const d=Math.abs(C[i]-C[j]);if(!d||d>=n)throw Error("color");}
  }
  if(ports[0]===ports[1])throw Error("socket");
 }
}
function grow(E,G,h){
 const k=E.length,n=E.flat().length-k,out=Array.from({length:k},()=>[]);
 const order=G.map((g,i)=>i).filter(i=>G[i]).sort((i,j)=>G[i][0]-G[j][0]||G[j][1]-G[i][1]||i-j);
 for(let t=1;t<order.length;t++){const A=G[order[t-1]],B=G[order[t]];
  if(A[0]>B[0]||A[1]<B[1])throw Error("not nested");
 }
 let x=0,old=[];
 const emit=i=>{for(let t=0;t<h[i];t++)out[i].push(x++);};
 for(let gap=0;gap<=n;gap++){
  for(const i of order)if(G[i][0]===gap)emit(i);
  for(const i of [...order].reverse())if(G[i][1]===gap)emit(i);
  if(gap<n)old[gap]=x++;
 }
 return [E.map((e,i)=>[...e.map(t=>old[t]),...out[i]]),x];
}
let checks=0,boards=0;
for(const [E,C,G] of S){
 const k=E.length,n=E.flat().length-k;
 check(E,C,n);
 for(let i=0;i<k;i++)if(G[i]){
  const [a,b]=G[i],f=x=>+(x>=a)+ +(x>=b);
  if(a+b-1!==C[i]||a<0||b>n||a>b)throw Error("gap color");
  for(let j=0;j<k;j++)for(const x of E[j]){
   if(f(x)+f(C[j]-x)!==2)throw Error("old reflection");checks++;
  }
 }
 const h=Array(k).fill(0);
 function rec(i){
  if(i<k){for(let z=0;z<=(k<=6?(G[i]?5:0):0);z++){h[i]=z;rec(i+1);}return;}
  const [F,N]=grow(E,G,h);
  if(F.some((e,i)=>e.length!==E[i].length+2*h[i]))throw Error("size");
  check(F,C.map(c=>c+N-n),N);boards++;
 }
 rec(0);
}
return [checks,boards];
})()); // [9816,47962]
```
