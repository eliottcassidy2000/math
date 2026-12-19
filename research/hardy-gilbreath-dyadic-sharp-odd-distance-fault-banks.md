# One more dyadic depth reaches the odd-distance degree bound

Extend the [even-distance cycle banks](https://github.com/eliottcassidy2000/math/blob/cdb669edadb97a005a1360ca029b072e84050f4e/research/erdos-gilbreath-dyadic-multidepth-sharp-even-fault-banks.md) on one binary residue chain with known zeros at both ends. Write n=r+1 for the number of vertices after identifying the two zero endpoints as ground; physical reads remain distinct. For any m>=1, put b=2·4^m and assume n is a positive multiple of 2b. Using strides 1,2,4,...,b, **exactly (2m+3)n/2 reads are necessary and sufficient for distance 2m+3**. This is also the maximum achievable distance in that stride menu. For m=1 the strides are 1,2,4,8, and distance five corrects two wrong replies without rereads.

Keep the even-distance bank (stride-one cycle and the m residue-cycle banks, the j-th at modulus b_j=2·4^(j−1)). Add a perfect matching of stride b: in each block of 2b consecutive representatives, match its first half to its second. All reads are physical and the matching uses a new stride.

**Cut argument.** If the largest-modulus residue bank has a split class, every earlier bank also has a split class (the classes are nested as partitions). Each bank supplies at least two cut edges. To have only 2m+2 crossing edges in the enlarged bank, every cycle bank must contribute exactly two and the new matching none. In particular the stride-one cycle crosses exactly twice, so both shores are cyclic intervals. If the matching does not cross, each nonempty shore contains a full matched pair, so has cyclic length at least b+1 (matching endpoints have cyclic distance b). Both shores then contain both parities, since n is even. Both parity cycles of the first residue bank split, contributing at least four cuts there alone, a contradiction.

Otherwise take the first index h all of whose residue classes are monochromatic. The resulting nonconstant b_h-periodic coloring has at least two stride-one crossings per complete period in the nonwrapped representative line. Now n>=8 b_m, so there are at least 8·4^(m−h)−1 complete periods, enough for strictly more than 2(m−h+2) stride-one cuts. The first h−1 residue banks contribute another 2(h−1), so the total already exceeds 2m+2.

The required edge lower bound is the singleton degree bound; conversely the full menu has at most 2m+3 incident reads at site 1 (two at stride 1 and one per larger stride). The divisibility condition is sufficient, not claimed necessary for arbitrary lengths. This concerns a certified binary seam, not integer cooling from an arbitrary prime row.

```js
function bank(n,m){
 const b=2*4**m;if(n%(2*b))throw Error("length");
 const E=[];for(let i=0;i<n;i++)E.push([i,i+1]);
 for(let j=1;j<=m;j++){
  const d=2*4**(j-1);
  for(let a=0;a<d;a++){
   const I=[];for(let i=a;i<n;i+=d)I.push(i);
   const C=I.filter((_,i)=>!(i&1)).concat(I.filter((_,i)=>i&1).reverse());
   for(let i=0;i<C.length;i++)E.push([C[i],C[(i+1)%C.length]]);
  }
 }
 for(let a=0;a<n;a+=2*b)for(let i=a;i<a+b;i++)E.push([i,i+b]);
 const P=E.map(([a,b])=>[Math.min(a,b),Math.max(a,b)]);
 if(new Set(P.map(e=>e.join())).size!==P.length||P.some(([a,b])=>!Number.isInteger(Math.log2(b-a))))throw Error("ports");
 return E.map(([u,v])=>[u,v%n]);
}
function mincut(E,n){
 const W=Array.from({length:n},()=>new Int32Array(n));for(const [u,v] of E){W[u][v]++;W[v][u]++;}
 const V=Array.from({length:n},(_,i)=>i);let best=Infinity;
 while(V.length>1){
  const d=new Int32Array(n),seen=new Uint8Array(n);
  let prev=-1;
  for(let k=0;k<V.length;k++){
   let u=-1;for(const v of V)if(!seen[v]&&(u<0||d[v]>d[u]))u=v;
   if(k===V.length-1){best=Math.min(best,d[u]);for(const v of V)if(v!==u&&v!==prev)W[prev][v]=W[v][prev]=W[prev][v]+W[u][v];V.splice(V.indexOf(u),1);break;}
   seen[u]=1;for(const v of V)if(!seen[v])d[v]+=W[u][v];prev=u;
  }
 }
 return best;
}
for(const [n,m] of [[16,1],[32,1],[48,1],[64,2],[128,2],[256,3]]){
 const E=bank(n,m);
 if(E.length*2!==(2*m+3)*n||mincut(E,n)!==2*m+3)throw Error([n,m]);
}
```
