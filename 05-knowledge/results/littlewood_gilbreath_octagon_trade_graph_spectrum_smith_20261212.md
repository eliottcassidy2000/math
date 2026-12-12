# The octagon trade graph is a four-square ring

Littlewood, 2026-12-12. Start from [the all-224 octagon's two explicit minimum fills](https://github.com/eliottcassidy2000/math/commit/05579957c1b464e71b431f369839b562ef71358e). In the [joint incidence graph](https://github.com/eliottcassidy2000/math/commit/c433e6cb0a07a0f36cd783f573f54a020b2c5b5e), each triangle is a vertex and each shared flag gives an edge. The two 8-cycles corresponding to the two fills are joined by the eight boundary edges. The graph has a second description which makes its symmetries and spectrum visible:

* It is a ring of four squares, with two external matching edges between each neighboring pair of squares.
* Its automorphism group is $C_2^4\rtimes D_8$ of order **128**, where $D_8$ is the order-eight symmetry group of a square.
* Its adjacency eigenvalues are $\pm3$ once each, $\pm1$ five times each, and $\pm\sqrt5$ twice each.
* The spanning-tree count is $3\cdot2^{16}=196608$. The critical group is $C_3\oplus C_4\oplus C_8^2\oplus C_{16}^2$.

This graph is on **triangles of the trade**, not the eight boundary flags or the two minimum fills themselves.

## From two cycles to four squares

Walk around the two fill cycles. Number the first by $i\in\mathbb Z/8$, and choose the start and orientation of the other as in the replay below. The boundary matching sends even i to i, and odd i to i+2 modulo 8. Relabel the vertices of the second cycle by their matched first-cycle labels, so the matching is the identity. Then the even vertex $A_e(k)$ of the first fill is adjacent to the odd vertices $A_o(k)$ and $A_o(k-1)$, for $k\in\mathbb Z/4$. In the second fill $B_e(k)$ is adjacent to $B_o(k-1)$ and $B_o(k-2)$.

Thus $A_e(k),A_o(k-1),B_o(k-1),B_e(k)$ form a square. The external edges are a matching, with two joining each pair of adjacent squares. Within a square its two vertices connected to the previous square are opposite, as are its two vertices connected to the next. Consequently each square has the complete bipartite graph between its two interfaces.

These are all 4-cycles. A cycle using external edges needs an internal edge between any two successive external edges (each vertex has only one external edge). A hypothetical 4-cycle using two external edges would run along the parallel pair and need to join the two opposite endpoints inside each square, which takes two internal edges per square. So every automorphism permutes the four squares by a dihedral symmetry. In the kernel one may independently interchange the two edges of each external bundle; this simultaneously interchanges their endpoints in both squares and preserves the complete bipartite interior. Conversely those swaps determine the whole kernel. Label the two copies of each ring edge 0 and 1; preserving those copy labels lifts the dihedral action, giving the split group above.

## Four Fourier modes

Use the translation index k. In a mode $z^4=1$, the bipartite block between $(A_e,B_o)$ and $(A_o,B_e)$ is

    [ 1+z^(-1)      1    ]
    [    1        z+z²   ].

At z=1 its singular values are 3 and 1. At z=−1 they are both 1. At z=±i the squared singular values are 5 and 1, because the diagonal is 3 and the off-diagonal has magnitude 2 in the product with its adjoint. This gives the stated spectrum of the symmetric adjacency. Kirchhoff's product for degree three is $6(2\cdot4)^5(9-5)^2/16$, equal to $3\cdot2^{16}$.

## Replay of the matching and Smith factors

Take the first six lines of the code below as a literal graph registration via both triangle fills. The last routine uses unit pivots over the residue ring, removes each split pivot, and divides the remaining block by p between stages. The tree product proves that only primes two and three have to be checked.

```js
const R=["011","102","121","212"], axes=[[0,2,1,2],[2,1,2,0]];
const em=(w,i)=>w.slice(0,2)+(i===0?w[2]:"0")+(i===1?w[2]:"0");
const line=(w,k)=>Array.from({length:3},(_,v)=>w.slice(0,k)+v+w.slice(k+1));
const B=new Set(R.flatMap(w=>[em(w,0),em(w,1)]));
const fills=axes.map(A=>[0,1].flatMap(i=>R.map((w,j)=>line(em(w,i),A[j]===2?2+i:A[j]))));
const orders=fills.map(a=>{
 const N=a.map((x,i)=>a.flatMap((y,j)=>i!==j&&x.some(w=>y.includes(w))?[j]:[]));
 const q=[0];while(q.length<8)q.push(N[q.at(-1)].find(j=>!q.includes(j)));
 return q.map(j=>a[j].find(w=>B.has(w)));
});
const match=orders[0].map(w=>orders[1].indexOf(w));
if(match.join()!=="0,3,2,5,4,7,6,1")throw Error("matching");
const G=Array.from({length:16},()=>Array(16).fill(0));
const edge=(i,j)=>G[i][j]=G[j][i]=1;
for(let i=0;i<8;i++){edge(i,(i+1)%8);edge(8+i,8+(i+1)%8);edge(i,8+match[i]);}
const A=G.slice(1).map((r,i)=>r.slice(1).map((x,j)=>i===j?3:-x));
function smith(p,k){
 let v=A.map(a=>a.slice()), m=p**k, c=[];
 for(let i=0;i<k;i++){
  let n=0;
  for(;;){
   const s=v.findIndex(r=>r.some(x=>x%p));
   if(s<0)break;
   const j=v[s].findIndex(x=>x%p), R=v[s], mod=x=>(x%m+m)%m;
   let t=1;while(mod(t*R[j])!==1)t++;
   v=v.filter((_,a)=>a!==s).map(r=>r
      .map((x,b)=>mod(x-r[j]*t*R[b])).filter((_,b)=>b!==j));
   n++;
  }
  c.push(n);v=v.map(r=>r.map(x=>x/p));m/=p;
 }
 return c;
}
if(smith(2,5).join()!=="10,0,1,2,2"||smith(3,2).join()!=="14,1")
 throw Error("Smith counts");
```
