# Erdős #1033 versus #600: saturating a triangle's degree sum without large books

2026-12-12. [Erdős #1033](https://www.erdosproblems.com/1033) asks for a large degree sum on one triangle just above the Mantel threshold. [Erdős #600](https://www.erdosproblems.com/600) asks how the edge threshold changes when one increases the required book size in graphs where every edge is in a triangle. The bridge is exact, but the density regimes are different. The results below do not require the [recent #1033 proof package](https://github.com/1337isnot1337/solved-conjectures/blob/4480a4d4a64d9e7940429b6200fd5cc80c02d958/results/erdos-1033-triangle-degree-sums/README.md), and establish neither asymptotic assertion in #600.

## The exact bridge and an obstruction to reversing it

For an edge uv, write b(uv)=|N(u)∩N(v)| for its book size. For a triangle T, write z_j(T) for the number of outside vertices joined to exactly j members of T. Then
```
Σ_(v∈T) d(v) = n + Σ_(e⊂T) b(e) − z_0(T) − z_3(T).
```
Indeed, the left side is 6+z₁+2z₂+3z₃, and the sum of books is 3+z₂+3z₃. Large triangle degree sum forces a book: the triangle contains an edge of book at least ceil((Σd−n+z₀+z₃)/3). On the cap-k side of #600 every triangle has degree sum at most n+3k, and equality requires all three books to hit the cap and every outside vertex to see one or two corners. A large book alone does not force a large triangle degree sum if the outside (z_0) deficit is large; a fixed book plus arbitrarily many isolated vertices illustrates the exact cancellation. In particular, the #1033 asymptotic threshold does not distinguish the bounded consecutive book levels of #600.

## Sharp local score compatible with an arbitrary large background

Let M_k(n) be the maximum number of edges in an n-vertex graph with every edge in 1,…,k triangles. In the convention of #600, e(n,r)=M_(r−1)(n)+1. From *any* n-vertex graph in the cap-k class with m edges, we build an N=2n+3k vertex graph still in the cap-k class, having at least 4m/9+3n+6k−3 edges and containing a triangle of degree sum exactly N+3k. Thus the degree-sum upper envelope can coexist with a constant proportion of a #600-extremal edge count, after the displayed change of order. It is not just a small isolated equality example.

Randomly color vertices in three colors and retain exactly the edges contained in some rainbow triangle. Every old edge has at least one witness, which is rainbow with probability 2/9. Some resulting tripartite, triangle-supported subgraph has at least 2m/9 edges, still with books ≤k. Make two disjoint copies, match corresponding vertices across the copies, and add an apex for each color. A vertex in either copy sees only its color's apex. Matching edges and apex spokes lie in exactly one triangle, formed by a matched pair and its common apex. No old edge acquires an apex as a new page because old edges are between colors; no old edge gains a cross-copy page because no vertex has two cross-copy neighbors. Join the three apices by a triangle. At each of its three edges attach k−1 new vertices, each joined to just that pair, so those edges have book size exactly k. Every exterior vertex now sees one or two corners, with no exceptions. The displayed equality and edge count follow.

## A same-order operation for the finer #600 threshold

A high-degree vertex can be cloned at the cost of raising the book cap just one. To keep order fixed, remove a different vertex w. Delete exactly the edges whose only page was w; write p(w) for their number. These edges are already triangle-free after w is removed, so deleting them destroys no remaining triangles. In this smaller triangle-supported graph clone a surviving vertex v as a nonadjacent twin. An old edge in its neighborhood gains one page, all others gain none, and both twin spokes have the old book sizes. The gain over the original edge count is exactly
```
d(v) − d(w) − p(w) − 1_(vw is an edge) − p_v(w),
```
where p_v(w) counts those private w-edges incident to v. Here p(w)≤k·d(w)/2 by summing the sizes of books on the w-spokes, each triangle counted twice. Thus on a cap-k extremal graph this is a lower certificate for M_(k+1)(n)−M_k(n), with nonnegative gain available by not editing at all. It is useful when a high-degree vertex and a low-degree inexpensive deletion coexist, not a proof that extremizers always have this spread.

## Replay

The dependency-free JavaScript checks the exact identity on every output triangle, the book cap for every edge, and the edge and vertex counts for the lift on all triangle-supported input graphs through five vertices. It finds a rainbow extraction by brute force only for the replay; the probability argument proves the general statement. Run in Node; success is silent.

```js
const ok=(b,s)=>{if(!b)throw Error(s)};
function prep(n,E){
 const A=Array.from({length:n},()=>Array(n).fill(0));
 for(const [i,j] of E)A[i][j]=A[j][i]=1;
 const B=(i,j)=>A[i].reduce((v,x,k)=>v+x*A[j][k],0);
 const D=A.map(r=>r.reduce((p,q)=>p+q,0));return {A,B,D};
}
const pairs=n=>Array.from({length:n},(_,i)=>Array.from({length:n-i-1},(_,t)=>[i,i+1+t])).flat();
function lift(n,E,C,k){
 const M=[...E,...E.map(([i,j])=>[i+n,j+n]),[2*n,2*n+1],[2*n,2*n+2],[2*n+1,2*n+2]];
 for(let i=0;i<n;i++)M.push([i,i+n],[i,2*n+C[i]],[i+n,2*n+C[i]]);
 let f=2*n+3;
 for(let i=0;i<3;i++)for(let j=i+1;j<3;j++)for(let u=1;u<k;u++,f++)M.push([2*n+i,f],[2*n+j,f]);
 return [f,M];
}
let tested=0;
for(let n=1;n<=5;n++){
 const P=pairs(n);
 for(let b=0;b<1<<P.length;b++){
  const E=P.filter((_,i)=>b>>i&1), {A,B}=prep(n,E);
  if(E.some(([i,j])=>B(i,j)===0))continue;
  const k=Math.max(1,...E.map(([i,j])=>B(i,j)));
  let opt=[],c0=[];
  for(let d=0;d<3**n;d++){
   const C=Array.from({length:n},(_,i)=>Math.floor(d/3**i)%3);
   const F=E.filter(([i,j])=>C[i]!==C[j]&&A[i].some((x,h)=>x&&A[j][h]&&C[h]!==C[i]&&C[h]!==C[j]));
   if(F.length>opt.length||d===0){opt=F;c0=C;}
  }
  ok(9*opt.length>=2*E.length,"rainbow extraction");
  const [N,H]=lift(n,opt,c0,k),L=prep(N,H);
  ok(N===2*n+3*k&&H.length===2*opt.length+3*n+6*k-3,"new size");
  for(const [i,j] of H)ok(L.B(i,j)>=1&&L.B(i,j)<=k,"book cap");
  const deg=L.D.slice(2*n,2*n+3).reduce((a,b)=>a+b,0);
  ok(deg===N+3*k,"apex triangle saturation");
  for(let i=0;i<N;i++)for(let j=i+1;j<N;j++)for(let l=j+1;l<N;l++)if(L.A[i][j]&&L.A[j][l]&&L.A[l][i]){
   let z=0,b3=0;
   for(let h=0;h<N;h++)if(h!==i&&h!==j&&h!==l){
    const a=L.A[i][h]+L.A[j][h]+L.A[l][h];z+=a===0;b3+=a===3;
   }
   ok(L.D[i]+L.D[j]+L.D[l]===N+L.B(i,j)+L.B(j,l)+L.B(l,i)-z-b3,"exact triangle identity");
  }
  tested++;
 }
}
ok(tested>=100,"census covers nonempty boards");
```
