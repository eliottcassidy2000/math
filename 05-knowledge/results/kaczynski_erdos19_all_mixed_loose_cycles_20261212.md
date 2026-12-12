# Every mixed loose cycle has a no-slack chart (Erdős #19)

For the [Erdős #19 coloring problem](https://conjectures.io/problems/erdos19-erdos-19), a loose cycle of any length \(k\ge3\) and arbitrary cyclic large-edge sizes \(r_i\ge3\) has a consecutive integer endpoint-sum chart of exactly \(\sum_i(r_i-1)\) sites. Hence an arbitrary disjoint collection of such cycles, along with any compatible ordinary pairs, fits the ambient \(n\)-color bound. This does not settle arbitrary large-edge intersection graphs or the full formal problem.

An even edge size is handled by [Riemann's wrap](https://github.com/eliottcassidy2000/math/commit/df8582fd6e00b93def577afdd2d38c0f3b82f98b). For all-odd sizes, use the [triangles](https://github.com/eliottcassidy2000/math/commit/7ff790e13e61ee1f3b8535a0f8a423dc0ae93bc9), [pentagons](https://github.com/eliottcassidy2000/math/commit/10b1882e38593ea43ba3d26eb8535dcbf949efb2), and the [all-order even-length construction](https://github.com/eliottcassidy2000/math/commit/c0145ce5004a2b89a7e5bd8861101daa842f21d5). The construction below closes the remaining odd lengths \(k\ge7\).

## Four fixed triples and an alternating reflection path

Start on \(N=2k\) labels with \(m=k-4\), an odd integer at least three. On the middle interval \([3,N-6]\), the two reflections of sums \(N-3,N-1\) alternate along one path \(t_0,\ldots,t_{2m-1}\):
\[
 t_{2j}=3+2j,\qquad t_{2j+1}=3+(2m-1-2j).
\]
Indeed \(t_{2j}+t_{2j+1}=N-3\) and \(t_{2j+1}+t_{2j+2}=N-1\). All \(2m\) labels occur once. Write \(s=t_{2m-2}=N-7\); its \(N-1\) partner is \(t_{2m-3}=6\). The initial four triples and colors are
\[
 (\{s,0,N-1\},N-1),\quad(\{0,2,N-2\},N-2),\quad
 (\{2,N-4,N-5\},N-3),\quad(\{N-4,1,N-3\},N-2).
\]
Then take \(F_0=\{1,t_0,t_1\}\) at color \(N-3\), and for \(1\le i<m\) take \(F_i=\{t_{2i-1},t_{2i},t_{2i+1}\}\) at color \(N-3\) for even \(i\) and \(N-1\) for odd \(i\). The last \(F_i\) meets the first of the four fixed triples at \(s\). Every consecutive pair shares exactly one different socket, all nonconsecutive edges are disjoint, and all \(N\) labels occur.

For odd \(i\), the left and middle entries of \(F_i\) reflect to each other, and its right entry borrows its mate from \(F_{i+1}\). For positive even \(i\), the middle and right entries reflect to each other, and its left entry borrows from \(F_{i-1}\). Since \(m-1\) is even, no tail request points outside the path. The endpoint \(1\) of \(F_0\) borrows \(N-4\) from the last fixed triple. The other borrowings of the fixed triples are: the first borrows 6 at \(s\); the second borrows \(N-4\) at 2; the third borrows 1 at \(N-4\); and the fourth borrows 2 at \(N-4\). Each prospective pair therefore lies in some large edge, preventing an ordinary-edge conflict by linearity. Adjacent color gaps are 1 or 2, including the cyclic wrap.

## Three reusable slots grow every edge independently

Use gap pairs \((0,N),(1,N-2),(3,N-5)\), which have colors \(N-1,N-2,N-3\), respectively. For the inner two cuts, the peeled partner components are
\[
 \{0,N-2,N-1\},\qquad \{1,2,N-5,N-4,N-3\}.
\]
In the first, every required exterior pair joins 0 on the left to a right label; in the second every required pair joins 1 or 2 on the left to a right label. No required pair joins either component to the middle. Thus each slot obeys the exact common-shift identity. All edges of a color can use its slot: ties are opened in one order and closed in reverse. By the weakly nested insertion rule, adding \((r_i-3)/2\) sites at both ends of the slot assigned to edge \(i\) grows that edge alone, while all large colors shift by one common amount. This proves the chart for arbitrary odd sizes.

Finally translate component charts to occupy disjoint contiguous blocks. Use the two endpoint labels' sum modulo ambient \(n\) for each ordinary pair. A large edge color can only conflict with a pair using its prescribed mate in the same translated component, which is ruled out by the partner condition. The adjacent large colors remain distinct modulo \(n\), and disjoint components introduce no incidence conflict.

## Exact replay

```javascript
console.log((function(){
function oddSeed(k){
 if(k<7||!(k%2))throw Error("odd k>=7");
 const m=k-4,N=2*k;
 const t=i=>3+(i%2?2*m-i:i);
 const s=t(2*m-2);
 const E=[[s,0,N-1],[0,2,N-2],[2,N-4,N-5],[N-4,1,N-3],[1,t(0),t(1)]];
 const C=[N-1,N-2,N-3,N-2,N-3];
 for(let i=1;i<m;i++){E.push([t(2*i-1),t(2*i),t(2*i+1)]);C.push(N-3+2*(i%2));}
 const G=C.map(c=>c===N-1?[0,N]:c===N-2?[1,N-2]:[3,N-5]);
 return [E,C,G];
}
const S=Array.from({length:12},(_,i)=>oddSeed(7+2*i));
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
  if(i<k){for(let z=0;z<=(k===7?3:k===9?2:0);z++){h[i]=z;rec(i+1);}return;}
  const [F,N]=grow(E,G,h);
  if(F.some((e,i)=>e.length!==E[i].length+2*h[i]))throw Error("size");
  check(F,C.map(c=>c+N-n),N);boards++;
 }
 rec(0);
}
return [checks,boards];
})()); // [13380,36077]
```
