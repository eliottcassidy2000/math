# The operation tetrahedron: one persistent collision and one that dies at the next bit

Take the actual parity-routed functions of [HYP-3723](https://github.com/eliottcassidy2000/math/commit/17eca360f59d50a7f18e8e325db16a87a6f6bc91): \(f(n)\) is the odd member of \(\{n,n+1\}\) and \(g(n)=\lceil n/2\rceil\). This is a documented choice, not a unique interpretation of the unspecified pair in the [September seams](../05-knowledge/results/arithmetic_seams_20260921_operations.md).

## The four readings and their refinement tree

Put \(g=u,\ f=2u+s\), with \(s=+1\) on \(n=2u\) and \(s=-1\) on \(n=2u-1\). The two legs are the sum \(S=f+g\) and product \(P=fg=T_n\); the four marks are \((f,S,P,g)\). At precision \(2^k\), inputs are \(n\bmod 2^{k+1}\), equivalent to \(u\bmod 2^k\) and the sheet \(s\). Within either sheet, both readings separately permute the residues: \(S=3u+s\) and \(P(u)-P(v)=(u-v)(2(u+v)+s)\), with the second factor odd.

At the same sum,
\[
g=(S-s)/3,\qquad f=(2S+s)/3,\qquad P_s(S)=(2S^2-sS-1)/9.
\]
The product difference is \(-2S/9\). There are therefore exactly **two double fibers** of \((S,P)\bmod 2^k\), at \(S=0,2^{k-1}\) for each \(k\ge1\). Every other nonempty fiber is a singleton. The two inputs in each double fiber are related by \(n\mapsto-1-n\), which sends \((f,g,S,P)\) to \((-f,-g,-S,P)\). At a fixed nonzero two-adic \(S\), the first precision separating the sheets is \(k=2+v_2(S)\).

The double fiber at \(S=0\) has two double children at precision \(k+1\), over \(S=0,2^k\). The other double fiber has none. In the inverse limit the only collision is \(n=-2/3,-1/3\), with factor pairs \((1/3,-1/3)\) and \((-1/3,1/3)\): an actual swap. At the nonlifting double fiber the unordered pairs themselves are distinct for \(k\ge2\). Direct matching would require \(2=0\bmod 2^k\) and cross matching would require \(S=0\bmod 2^k\). This is an exact failure of reconstructing unordered roots from the sum and product over a finite ring.

Exactly one parity bit is needed to resolve a double fiber and no bit elsewhere. Within a sheet either leg is an invertible binary clock; it is the loss of the sheet that creates the ambiguity.

## The same test with a p-state palette

For a prime \(p\), choose \(s=0,\ldots,p-1\) and let \(u\) vary modulo \(p^k\). Set \(f=pu+s,\ g=u\); these representatives at \(p=2\) are not the inherited \(+1,-1\). The sum always permutes each sheet, while the product does so on all nonzero sheets by \(P(u)-P(v)=(u-v)(p(u+v)+s)\), and not on the zero sheet. Comparing at the same sum gives
\[
(p+1)^2(P_s-P_t)=(s-t)((1-p)S-s-t).
\]
For distinct labels, \(s-t\) is a unit. Each pair has one double fiber per precision, every such fiber lifts uniquely as a double fiber at the next precision, and no three distinct labels collide: equations for \(s,t\) and \(s,r\) at the same sum force \(t=r\bmod p^k\). Hence exactly \(p(p-1)/2\) double fibers, all persistent. The extra dyadic branch above comes from the valuation-one difference of the two odd representatives, not from having two states per se. This is a local palette model, not a classification of colored tournaments.

## Three archived mechanisms to transfer

- [Hyperoperation grid addresses](https://github.com/eliottcassidy2000/math/commit/0b2df645bdbe73f402357bb653b0257338b0256f): before attaching the ordered power reading, retain the label only where the two legs actually forget it. The present result does not define variable exponentiation on these residue rings.
- [Harmonic sphere-corner four](https://github.com/eliottcassidy2000/math/commit/9ff2b90aa25721226ce314eb7008d005c62bb3ec): test a proposed relabeling both on the finite layers and on their coherent lifts. Only the limiting collision here is an actual swap; the logarithm sheet required for variable complex powers is a separate issue.
- [Gaussian orientation to cubic geometry](https://github.com/eliottcassidy2000/math/commit/2e8bed42c0df9896f1f9de218eded80e7127d112): compare a genuine pair of sign choices against spurious finite sign ambiguity before quotienting. No claim about Gaussian factorization or any new Fermat prime follows here.

## Exact replay

```js
(() => {
 const assert=(x)=>{if(!x) throw Error("certificate failed");};
 const mod=(x,m)=>((x%m)+m)%m;
 let binary=0, palette=0;
 for(let k=1;k<=16;k++){
   const m=2**k, inv3=(m%3===1 ? 2*m+1 : m+1)/3;
   const fibers=new Map(), parity=[new Set(),new Set()];
   for(let n=0;n<2*m;n++){
     const s=n%2 ? -1 : 1,g=Math.ceil(n/2),f=2*g+s;
     const S=mod(f+g,m),P=mod(f*g,m),key=S+":"+P;
     const array=fibers.get(key)??[];array.push([n,f,g]);
     fibers.set(key,array);parity[n%2].add(P);
     assert(mod(S-s,m)*inv3%m===g%m);
     binary++;
   }
   assert(parity.every(x=>x.size===m)&&fibers.size===2*m-2);
   for(const [key,a] of fibers){
     if(a.length!==2){assert(a.length===1);continue;}
     const S=+key.split(":")[0];
     assert(S===0||S===m/2);
     const [u,v]=a;
     assert(mod(u[0]+v[0]+1,2*m)===0);
     const same=(i,j)=>mod(u[i]-v[j],m)===0;
     if(k>=2)assert(((same(1,1)&&same(2,2))||(same(1,2)&&same(2,1)))===(S===0));
   }
 }
 for(const p of [3,5,7,11,13,17,19,23,29,31]) for(let k=1,m=p;m<=30000&&k<=3;k++,m*=p){
   const fs=new Map();
   for(let s=0;s<p;s++) for(let g=0;g<m;g++){
     const f=p*g+s,S=(f+g)%m,P=f*g%m,key=S+":"+P;
     const a=fs.get(key)??[];a.push(s);fs.set(key,a);
     palette++;
   }
   let doubles=0;
   for(const [key,a] of fs){
     assert(a.length<=2);
     if(a.length===2){
       doubles++;assert(mod((1-p)*Number(key.split(":")[0])-a[0]-a[1],m)===0);
     }
   }
   assert(doubles===p*(p-1)/2);
 }
 return {binary,palette};
})()
```
