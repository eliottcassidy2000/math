# The odd diamond-zero metagraph is an adjacent-toggle necklace graph

This adds a move-level map to [Littlewood's Ferrers rail zero fiber](https://github.com/eliottcassidy2000/math/commit/3eef37c6b37c04787560a44f1491778b1ebb708e) and the [A000568 frontier](hardy_a000568_verified_frontier_20261211.md). For odd N, work in the **induced** ordinary arc-reversal metagraph on locally transitive tournaments (the unmarked diamond-zero fiber of the arbitrary cross-arc board). It is the connected graph of binary necklaces modulo rotation and global complement, with an edge for toggling a neighboring equal pair 00↔11, including across the seam. Discard loops and parallel edges in the simple graph. The bridge concerns the observer fiber, not actual cells of a single-seed Rule 30 orbit.

## Why just the consecutive arcs survive

A local order is a switch of a linear order, and its cyclic order can be read from the oriented triangle product, which switching preserves. See [Babai and Cameron's oriented two-graph definition and local orders](https://www.combinatorics.org/ojs/index.php/eljc/article/download/v7i1r38/pdf), and [Brouwer's sign coordinates](https://ir.cwi.nl/pub/6805). A single flip of arc uv negates the sign of precisely the triples containing u,v. If the endpoints are consecutive, exchanging their positions in the circular order negates exactly those triples; the switched linear-order model after the exchange is again local.

If they are not consecutive, cut the circle at u and switch to its linear representative. There is a vertex w strictly between u and v and another x strictly after v. After the flip u,w,v form a directed triangle and all three beat x. This is a diamond, forbidden in a local order. Switching commutes with the flip and locality is invariant under switching, so the test holds in the original board as well.

## From the cut signs to the move

In a chosen linear cut let s_i be the switch bits, and let t_i=s_i XOR (i mod 2), with zero-based indices. Exchanging two consecutive cut positions interchanges their two switch bits. In the alternating t coordinates this leaves a mixed pair unchanged and toggles an equal pair. Changing the cut rotates t up to overall complement because the length is odd: in the linear switch bits a cut past one vertex moves it to the end and toggles its sign. Thus the same rule applies at the seam. The global complement represents the same switching operation.

To see connectivity use the s coordinates. Interior adjacent swaps can put any chosen two ones at the endpoints; a seam move toggles both to zero (the endpoint indices have the same parity). Interior swaps preserve weight, seam moves can reduce it by two, and global complement interchanges parity at odd length. Therefore every class reaches the class represented by zero switch bits.

## Independent finite check and a metric question

Our background scout obtained the move algebra and checked 1,336 single flips. I independently rebuilt every switched board from the necklaces, canonically relabeled the resulting tournaments, checked the diamond criterion, and compared adjacent-toggle neighbor sets to the actual arc flips. The same counts were recovered:

| Odd size N | Classes | Simple edges | Intrinsic diameter |
|---:|---:|---:|---:|
| 3 | 2 | 1 | 1 |
| 5 | 4 | 3 | 3 |
| 7 | 10 | 13 | 6 |
| 9 | 30 | 59 | 10 |

The same replay found no shortcut of length two through a nonlocal class at sizes 5, 7, or 9. This does **not** exclude longer shortcuts or prove an all-size diameter law. The numbers suggest an intrinsic triangular diameter. The next section proves its lower bound at all sizes, but not the all-pair upper bound.

~~~js
function all(n, upto){
 const E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);
 const model=(t)=>{const s=[...t].map((v,i)=>Number(v)^(i&1)),A=new Uint8Array(n*n);for(const [i,j] of E){A[i*n+j]=1^s[i]^s[j];A[j*n+i]=1^A[i*n+j];}return A;};
 const canonMemo=new Map();
 const key=A=>E.map(([i,j])=>A[i*n+j]).join("");
 function canon(A){
  const k=key(A);if(canonMemo.has(k))return canonMemo.get(k);
  let C=Array(n).fill(0), groups;
  for(;;){
   const d=Math.max(...C)+1;
   const label=C.map((u,i)=>{const a=Array(d).fill(0);for(let j=0;j<n;j++)a[C[j]]+=A[i*n+j];return u+":"+a.join(",");});
   const Q=[...new Set(label)].sort(),R=label.map(x=>Q.indexOf(x));
   if(R.join()===C.join())break;
   C=R;
  }
  groups=Array.from({length:Math.max(...C)+1},(_,c)=>C.flatMap((v,i)=>v===c?[i]:[]));
  const P=groups.flat();let min=null,ix=0;
  function per(group,start){
   if(group===groups.length){
    let t="";for(const [i,j] of E)t+=A[P[i]*n+P[j]];
    if(min===null||t<min)min=t;return;
   }
   const end=start+groups[group].length;
   function go(i){if(i===end){per(group+1,end);return;}for(let j=i;j<end;j++){[P[i],P[j]]=[P[j],P[i]];go(i+1);[P[i],P[j]]=[P[j],P[i]];}}
   go(start);
  }
  per(0,0);canonMemo.set(k,min);return min;
 }
 const from=c=>{const A=new Uint8Array(n*n);E.forEach(([i,j],h)=>{A[i*n+j]=Number(c[h]);A[j*n+i]=1^A[i*n+j];});return A;};
 function good(A){
  for(let i=0;i<n;i++)for(const d of [0,1]){
   const S=Array.from({length:n},(_,j)=>j).filter(j=>i!==j&&A[i*n+j]===d);
   for(let a=0;a<S.length;a++)for(let b=a+1;b<S.length;b++)for(let c=b+1;c<S.length;c++){
    const [i,j,k]=[S[a],S[b],S[c]];
    if(A[i*n+j]===A[j*n+k]&&A[j*n+k]===A[k*n+i])return false;
   }
  }return true;
 }
 const graph=new Map(),labels=new Map();
 const necklace=t=>{const a=[];for(const x of [t,[...t].map(v=>1-Number(v)).join("")])for(let i=0;i<n;i++)a.push(x.slice(i)+x.slice(0,i));return a.sort()[0];};
 for(let x=0;x<2**n;x++){const t=x.toString(2).padStart(n,"0");if(t===necklace(t)){const c=canon(model(t));if(labels.has(c))throw Error("different necklaces same board");labels.set(c,t);}}
 let tests=0;
 for(const [c,t] of labels){
  const A=model(t), neighbors=new Set;
  for(const [i,j] of E){A[i*n+j]^=1;A[j*n+i]^=1;
   const ok=good(A);if(ok!==(j-i===1||j-i===n-1))throw Error([n,t,i,j]);
   if(ok){const e=canon(A);if(!labels.has(e))throw Error("unseen local");if(e!==c)neighbors.add(e);}
   A[i*n+j]^=1;A[j*n+i]^=1;tests++;
  }
  const M=new Set;
  for(let i=0;i<n;i++){const j=(i+1)%n;if(t[i]===t[j]){const u=[...t];u[i]=u[j]=1-Number(t[i]);M.add(canon(model(u.join(""))));}}
  M.delete(c);
  if([...M].sort().join()!==[...neighbors].sort().join())throw Error([n,t,"move"]);
  graph.set(c,neighbors);
 }
 const adj=new Map();
 const neighbors=c=>{if(adj.has(c))return adj.get(c);const a=from(c),V=new Set;for(const [i,j] of E){a[i*n+j]^=1;a[j*n+i]^=1;V.add(canon(a));a[i*n+j]^=1;a[j*n+i]^=1;}V.delete(c);adj.set(c,V);return V;};
 const output={n,classes:labels.size,edges:[...graph.values()].reduce((z,v)=>z+v.size,0)/2,tests};
 let shortcut=null,maxd=0;
 for(const [u,t] of labels){
  const D=new Map([[u,0]]),queue=[u];
  for(let i=0;i<queue.length;i++)for(const v of graph.get(queue[i]))if(!D.has(v)){D.set(v,D.get(queue[i])+1);queue.push(v);}
  if(D.size!==labels.size)throw Error("disconnected");
  for(const d of D.values())maxd=Math.max(maxd,d);
  if(upto)for(const x of neighbors(u))if(!graph.has(x))for(const v of neighbors(x))if(D.has(v)&&D.get(v)>2)shortcut??={t,other:labels.get(v),inside:D.get(v),middle:x};
 }
 return {...output,maxd,shortcut};
}
console.log([all(3,false),all(5,true),all(7,true),all(9,true)]);
~~~

## An exact all-order distance: carousel to transitive

For N=2m+1, the distance from the carousel to the transitive class is **m(m+1)/2**, both inside the local-order graph and in the full metagraph. To see the lower bound, the carousel has all outdegrees m, while the transitive tournament has outdegrees 0,1,...,2m in some order. Their ℓ¹ degree gap is m(m+1), regardless of the final permutation. An arc flip changes just two degrees by one.

For a matching internal path take the constant t necklace. Its s word is the alternating list 0101...0. The resulting tournament is the carousel (equivalently, the alternating switch of the linear order, whose row sums are zero). Sort the s list into 0...01...1 by swapping adjacent inversions. Each such swap is an allowed consecutive flip. The number of inversions is m(m+1)/2. At the end, switching two contiguous blocks only reverses their cross order, so that final tournament is transitive. Thus this pair has no shortcut of *any* length outside the local-order graph. The observed triangular diameters are therefore a lower bound at all sizes; an all-pair upper bound is still open here.
