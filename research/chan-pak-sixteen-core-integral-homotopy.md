# Integral homotopy type of the sixteen-vertex prime core

Take the explicit transitive flag in the [mod-two calculation](https://github.com/eliottcassidy2000/math/commit/8f3556093c458715c6103fc29366b2637a9ee71c). The upper core has homotopy type S³ ∨ S⁴, not just the mod-two Betti numbers of that wedge. The lower flag is contractible by the preceding note.

Use signed simplicial boundaries with increasing vertex order. The following exact BigInt reduction finds only unit pivots, in ranks (15,105,371,678,588,196,21). It uses elementary integral column operations and sign changes. After the reduction the image has a basis of columns with distinct leading rows and unit lead coefficients. Restricting to the pivot rows gives a unit triangular matrix after sorting, so the image is a primitive subgroup of its target. Consequently every integral homology group is torsion-free. The face counts then show that the only reduced integral homology is Z in degrees 3 and 4.

The preceding triangle replay proves simple connectivity. H₂=0 implies π₂=0 by Hurewicz, and a map f:S³→X representing a generator of H₃ is an isomorphism on π₃. Replace f by the inclusion in its mapping cylinder. The pair (X,S³), with this convention, is 3-connected by the homotopy exact sequence. Relative Hurewicz identifies π₄(X,S³) with H₄(X,S³). The maps π₄(X)→π₄(X,S³) and H₄(X)→H₄(X,S³) are respectively surjective and an isomorphism, by the exact sequences and the degree-three isomorphisms. Thus the generator of H₄ is represented by a map S⁴→X. The two sphere maps together induce a homology equivalence S³∨S⁴→X. Both are simply connected CW complexes, so this is a homotopy equivalence.

```js
const A=[142,284,568,1136,2145,4163,8199,19326,22141,27771,22775,29039,25311,17855,32895,16383];
const n=A.length,f=Array.from({length:n+1},()=>[]),ok=[1];
for(let s=1;s<1<<n;s++)for(let t=s;t;t&=t-1){
 const b=t&-t,i=31-Math.clz32(b);
 if(ok[s^b]&&((s^b)&A[i])===(s^b)){
  ok[s]=1;let c=0;for(let j=s;j;j&=j-1)c++;f[c].push(s);break;
 }
}
const ranks=[];
for(let d=2;d<=8;d++){
 const ix=new Map(f[d-1].map((s,i)=>[s,i])),piv=new Map();
 for(let s of f[d]){
  const a=new Map();let z=1n;
  for(let t=s;t;t&=t-1){a.set(ix.get(s^(t&-t)),z);z=-z;}
  while(a.size){
   const b=Math.min(...a.keys()), x=a.get(b);
   if(!piv.has(b)){
    if(x!==1n&&x!==-1n)throw Error('nonunit');
    piv.set(b,[...a].map(([j,v])=>[j,v*x]));break;
   }
   for(const [j,v] of piv.get(b)){
    const w=(a.get(j)||0n)-x*v;
    if(w)a.set(j,w);else a.delete(j);
   }
  }
 }
 ranks.push(piv.size);
}
if(ranks.join()!=='15,105,371,678,588,196,21'||f.slice(1,9).map(x=>x.length).join()!=='16,120,476,1050,1267,784,217,21'||f.slice(9).some(x=>x.length))throw Error('certificate');
```
