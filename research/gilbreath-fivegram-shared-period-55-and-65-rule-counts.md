# Five-gram slot-ten rule counts at shared-start periods 55 and 65

With a shared legal start at every prime, the [new period branches](https://github.com/eliottcassidy2000/math/blob/82d20eddd492d086b9ca5a90b40567d24584a305/research/gilbreath-fivegram-which-periods-need-only-one-exception.md) have sharply different numbers of working one-exception bit sensors, counted up to output complement: **2^21 at period 55**, and **2^15 at period 65**. In both branches, the only exception is at 2. More generally let W be the odd primorial through 19. For m=Mk with M∈{55,65} and gcd(m,W)=M, the counts are respectively **2^(22k−1)** and **2^(16k−1)**.

## All relaxed incidences are actual pumpable constraints

The source classifies possible fixed/free slot values using the 22 literal first-hit templates. Retain the *directed* incidence from the fixed actual anchor to the free background class, rather than immediately forgetting orientation. The local checks at the prime factors of M produce all candidate incidences. To prove each is realized, for each template evaluate the first fourteen rows asymptotically in the free value x, carrying affine pairs. When their first failures differ, the decision holds for every sufficiently large x, independent of the common final gap. At all remaining primes through 19 require some permissible x and terminal residue; the choices combine by CRT. The pinning and total imply at most 20 distinct offset sites across both words, so no larger prime imposes a wheel constraint. The CRT construction can choose free coordinates arbitrarily large and distinct. The replay shows each of the 42 or 62 directed incidences has such a pumpable template. The separate literal edge 4–10 has the published common-wheel witness.

## Count by components and lift

Make one vertex for each background residue, plus a vertex for the actual value 2. Join the literal pair, and for each incidence join the actual anchor to the free residue; redirect the anchor 2 to its exceptional vertex. Every edge requires opposite bits. The pump from 2 into its own background class forces an actual exception, rather than allowing the two vertices to agree. The known rules give bipartiteness. At M=55 the graph has 22 components and 33 background residues that are free targets; at M=65 it has 16 components and 49 free targets. Count one bit per component and divide by two for global complement.

Under the stated lifting hypothesis, each free target lifts to all k classes reducing to it, with exactly the same actual anchor neighbors. This attaches k−1 extra vertices per active fiber without changing the component count. In every background fiber with no such target, only the actual bounded anchor, if any, can interact; the added k−1 vertices are isolated. There are 55−33=22 and 65−49=16 such fibers. The count follows. No consecutive-prime realization is asserted.

## Replay

Run the [width-15 template replay](https://github.com/eliottcassidy2000/math/blob/3fea0765d336d08c940fc0f5a37f38c06815c32d/research/gilbreath-fivegram-slot-ten-sharp-ordered-quantizers.md) up to the definition of R and the source's definition of local, then append:

```js
function affDepth(L,V,j){
 let a=L.map(i=>i===j?[1,0]:[0,V[i]]);if(a.some(([s,b])=>b===null))throw Error("unexpected free before tail");
 for(let d=0;a.length;d++){
  if(a[0][0]||a[0][1]!==1)return d;
  a=a.slice(1).map(([m,b],i)=>{m-=a[i][0];b-=a[i][1];if(m<0||m===0&&b<0){m=-m;b=-b}return [m,b]});
 }return L.length;
}

for(const [M,P,L,nc,free] of [[55,[5,11],42,22,22],[65,[5,13],62,16,16]]){
 const U=new Set(),A=new Set();
 for(const [a,b,V] of R){
  let i=a[9],j=b[9];
  if(V[i]!==null&&V[j]!==null){if([V[i],V[j]].sort((a,b)=>a-b).join()!=="4,10")throw Error("literal");continue;}
  if(V[i]===null)[i,j]=[j,i];
  const pump=affDepth(a.slice(0,-1),V,j)!==affDepth(b.slice(0,-1),V,j)
   &&[3,5,7,11,13,17,19].filter(p=>!P.includes(p))
      .every(p=>Array.from({length:p},(_,x)=>x).some(x=>local(a,b,V,p,j,x,true)));
  for(let x=0;x<M;x++)if(P.every(p=>local(a,b,V,p,j,x,true))){
   const key=[V[i],x].join();U.add(key);if(pump)A.add(key);
  }
 }
 if(U.size!==L||A.size!==L)throw Error("directed incidence");
 const p=Array.from({length:M+1},(_,i)=>i),root=i=>p[i]===i?i:root(p[i]),targets=new Set();
 p[4]=10;
 for(const e of A){let [i,j]=e.split(",").map(Number);targets.add(j);if(i===2)i=M;p[root(i)]=root(j);}
 if(M-targets.size!==free||new Set(p.map(root)).size!==nc)throw Error("rank");
}
```
