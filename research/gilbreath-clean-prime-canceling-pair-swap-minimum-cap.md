# The cancelling pair-swap construction first occurs at prime 21,727

The [literal two-moment alias](https://github.com/eliottcassidy2000/math/blob/1346c4031392741fd36523c1b06240abc63f8be2/research/gilbreath-clean-prime-two-moment-alias-clearance-reversal.md) uses two disjoint swaps of prime pairs with equal one-site survival and equal oriented ratios of two-site survival. In this **paired-swap construction** the given prime cap **21,727 is sharp**. This does not rule out smaller arbitrary four-prime aliases.

The census visits 2,807,265 pairs of distinct primes in (335,21727], from 2370 primes. There are 714 shared singleton-survival classes and 934 oriented swaps. For each, orient from the smaller product of eligible counts to the larger, compare two-site survival ratios exactly, and require eight distinct prime names. The first match has eligible-count pairs (1170,1820) versus (750,14196) and (732,3026) versus (606,21716). Using one in each direction cancels both moments.

The integer hash only groups potential equal-mean pairs; exact reduced keys split spurious collisions, and all equal means share their hash. Encoded integers are below 2^52 so binary64 sorting is exact.

```js
const C=21727,P=[];for(let p=2;p<=C;p++)if(P.every(q=>q*q>p||p%q))P.push(p);
const A=P.filter(p=>p>335).map(p=>p-11),g=(a,b)=>b?g(b,a%b):a;
const n=A.length,T=new Float64Array(n*(n-1)/2);let z=0;
for(let j=1;j<n;j++)for(let i=0;i<j;i++){
 const a=A[i],b=A[j],s=a+b-1,t=a*b,d=g(s,t);
 const h=(Math.imul(s/d,0x45d9f3b)^Math.imul(t/d,0x119de1f3))&0x3fffffff;
 T[z++]=h*4194304+j*(j-1)/2+i;
}
T.sort();
const hash=x=>Math.floor(x/4194304),decode=x=>{
 const v=x%4194304,j=Math.floor((1+Math.sqrt(1+8*v))/2);return [A[v-j*(j-1)/2],A[j]];
};
const W=new Map();let cap=Infinity,groups=0,swaps=0;
for(let i=0,j;i<T.length;i=j){
 for(j=i+1;j<T.length&&hash(T[i])===hash(T[j]);j++);
 if(j-i<2)continue;
 const G=new Map();for(let k=i;k<j;k++){
  const [a,b]=decode(T[k]),s=a+b-1,t=a*b,d=g(s,t),key=[s/d,t/d].join();
  const V=G.get(key)??[];V.push([a,b]);G.set(key,V);
 }
 for(const L of G.values())if(L.length>1){
  groups++;L.sort((x,y)=>x[0]*x[1]-y[0]*y[1]);
  for(let i=0;i<L.length;i++)for(let j=i+1;j<L.length;j++){
   swaps++;
   const a=L[i],b=L[j],N=BigInt((a[0]-2)*(a[1]-2))*BigInt(b[0]*b[1]),
         D=BigInt((b[0]-2)*(b[1]-2))*BigInt(a[0]*a[1]),d=g(N,D),key=[N/d,D/d].join();
   const V=W.get(key)??[];
   for(const w of V){
    const Z=[...a,...b,...w[0],...w[1]];
    if(new Set(Z).size===8)cap=Math.min(cap,Math.max(...Z)+11);
   }
   V.push([a,b]);W.set(key,V);
  }
 }
}
if([n,z,groups,swaps,cap].join()!=="2370,2807265,714,934,21727")throw Error("census");
```
