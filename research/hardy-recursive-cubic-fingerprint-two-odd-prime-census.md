# Two odd-prime projective reads certify cubic fingerprint injectivity through order 2^49

The cubic recursive-defect fingerprint distinguishes every abelian 2-group type at each order 2^k for 2≤k≤49. This covers **1,091,743 types** across those orders, including **173,525** at order 2^49. This extends [Riemann's rational census](https://github.com/eliottcassidy2000/math/blob/f32a54b0f0c61d6b6221e6f0619cd4ea19dc6ef6/research/riemann-gilbreath-recursive-defect-cubic-fingerprint-census.md) and [Shannon's 2-adic census through 2^42](https://github.com/eliottcassidy2000/math/blob/c342aac6ace427104282601ea0e08bb03122ff45/research/shannon-shortest-extinction-cubic-fingerprint-2adic-group-atlas.md). It is not an all-order theorem.

Use Shannon's exact normalization: if R is the recursive count at rank sum k, set T=R/2^(2^k−k−1), and U=T(1−p), where p is the weighted terminal elementary-four probability. For a partition of k whose part a occurs m_a times with g_a larger parts, its child a is obtained by decreasing one a, with multiplicity c_a=(2^m_a−1)2^g_a. The pair satisfies T=Σc_a T_a² and U=Σc_a T_a U_a, and at order four the base pairs for cyclic and elementary are (1,1) and (3,0). The projective point [U:T] determines p exactly.

The certificate evaluates the pair at primes 10,000,019 and 10,000,079. A pole T=0 is an ordinary projective point as long as U≠0; a (0,0) would suspend the certificate rather than turn it into a collision claim. No (0,0) occurred at either prime in the stated range. Equal rational values force U₁T₂−U₂T₁=0 as an integer, so two different projective pairs imply different rationals with no heuristic assumption on modular collisions. Batch inverses use a single exponentiation per prime per order. The JS replay uses exact integers throughout: coefficient sizes before reduction are <2^49 and every modular product is <2^47. Parts are sorted; decreasing the first copy of an exponent does not require re-sorting.

```js
function fingerprint(K,pr){
const d=pr.length,mul=(a,b,p)=>a*b%p;
function pow(a,k,p){let z=1;for(;k;k>>=1){if(k&1)z=mul(z,a,p);a=mul(a,a,p);}return z;}
function* parts(n,l=1,a=[]){if(!n){yield a;return;}for(let i=l;i<=n;i++){a.push(i);yield* parts(n-i,i,a);a.pop();}}
let m=new Map([["1",pr.flatMap(()=>[1,0])]]),tot=0,ever0=Array(d).fill(0),out=[];
for(let k=2;k<=K;k++){
 let next=new Map;
 for(let a of parts(k)){
  const x=Array(2*d).fill(0),key=a.join(",");
  if(k===2){for(let j=0;j<d;j++){x[2*j]=a.length===1?1:3;x[2*j+1]=a.length===1?1:0;}}
  else for(let i=0;i<a.length;){let j=i+1;while(j<a.length&&a[i]===a[j])j++;const old=a[i];let ck;if(old===1)ck=a.slice(1).join(",");else{a[i]--;ck=a.join(",");a[i]=old;}const y=m.get(ck);if(!y)throw Error(ck);const mult=(2**(j-i)-1)*2**(a.length-j);
    for(let u=0;u<d;u++){const p=pr[u],f=mul(mult%p,y[2*u],p);x[2*u]=(x[2*u]+mul(f,y[2*u],p))%p;x[2*u+1]=(x[2*u+1]+mul(f,y[2*u+1],p))%p;}
    i=j;
  }next.set(key,x);
 }
 let rows=[...next.entries()],codes=rows.map(()=>[]);
 for(let j=0;j<d;j++){let p=pr[j],pref=[1],ts=rows.map(([,x])=>x[2*j]||1);for(let t of ts)pref.push(mul(pref.at(-1),t,p));let inv=pow(pref.at(-1),p-2,p);for(let i=rows.length-1;i>=0;i--){let [,x]=rows[i],T=x[2*j],U=x[2*j+1];if(!T&&!U)ever0[j]++;codes[i][j]=T?mul(U,mul(inv,pref[i],p),p):U?p:null;inv=mul(inv,ts[i],p);}}
 // With no projective-undefined entries, distinct tuples certify rational injectivity.
 if(codes.some(a=>a.includes(null)))return {failed:k,ever0,out};
 const seen=new Set(codes.map(a=>a.join(",")));if(seen.size!==rows.length)return{collision:k,out,ever0};
 tot+=rows.length;if(k%5===0||k===K)out.push([k,rows.length,tot]);
 m=next;
}return {out,ever0};}
function prime(p){for(let d=2;d*d<=p;d++)if(p%d===0)return false;return p>=2;}
const ps=[10000019,10000079];
if(!ps.every(prime))throw Error("not prime");
const r=fingerprint(49,ps);
if(r.failed||r.collision||r.out.at(-1).join()!=="49,173525,1091743")throw Error(JSON.stringify(r));
console.log(r);
```

The odd-prime chart is independent of a 2-adic precision bound. It certifies injectivity over this finite family, not a shortest modular bit budget, not a real gap estimate, and not a prime-gap lift.
