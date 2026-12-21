# Exact sevenfold prime pairs outside the common-tail grammar

The [anchor-chain marked transfer](https://github.com/eliottcassidy2000/math/blob/16317e6c2515dc6a696649670980bf5ea1d9b7ee/research/riemann-chan-pak-anchor-chain-marked-transfer-reset.md) gives concrete exact pairs beyond the single-feedback-vertex family. Two explicit examples:
```
count    ordered anchor gaps
89       0,1,0,2,0
623      0,0,0,0,0,0,3,0
1871     0,0,0,0,0,0,1,0,0,1,0
13097    0,3,0,1,0,5,0
```
The two starts are prime; 623=7·89 and 13097=7·1871. These four boards have respectively 9,12,14,17 vertices; an independent subset DP on each actual tournament verifies the supplied counts. In particular **neither 1871 nor 13097** can be made by deleting-to-transitive on one vertex, although both have explicit small anchor-chain witnesses. This is a finite addition to the exact catalogue, not a conjecture proof or a claim of global minimum tournament order.

## Complete census through 65,536

For odd primes p≤65,536 the coverage counts are:
```
neither  common-tail only  anchor-chain only  both
2928     2722              446                445
```
For prime p with 7p≤65,536, count a family only when it realizes *both* p and 7p:
```
neither complete   common-tail complete only   anchor-chain complete only   both complete
799                338                         12                           8
```
Of the first column, 66 can mix families and attain both heights. The earliest prime with an anchor-chain-complete pair but no common-tail-complete pair is 89. The first anchor-chain-complete pair for which the common-tail family realizes neither member is 1871.

Completeness uses two different height guards. In the anchor transfer a zero gap raises H by 2O+P, which may be zero at the initial rung but cannot be zero for two consecutive rungs on a reachable path; a positive gap strictly raises H. Indeed two successive zero gains require O=P=0 and then A+E=0, contradicting a nonzero state. Thus every branch is eventually cut by the height cap, and testing positive gap lengths terminates because their heights grow strictly with t. The common-tail reduction from the [binary count formula](https://github.com/eliottcassidy2000/math/blob/c4d23750e44d9805930ccabe3f237edadfd694f4/research/heraclitus-chan-pak-common-tail-binary-count-and-31.md) trims singleton components, forces initial 1 and terminal 0, and gives H≥1+2^(n−2) for word length n. Both checks are exact on these families. Both are known to have limitations; the [anchor-chain fixed-factor bound](https://github.com/eliottcassidy2000/math/blob/36c2067bd5909326712a042c4dd07dac9a1ca683/research/riemann-chan-pak-anchor-chain-prime-spectrum-limit.md) is asymptotic and goes beyond this census.

## Fully repeatable check

```js
console.log((()=>{
const X=65536,A=new Map(),B=new Map();
const step=([a,o,e,p],t)=>t?[a+2*e+p,0,0,2**t*(a+o+e+p)]:[a+2*e+p,a+e,o,p];
const H=q=>q[0]+2*q[2]+q[3], order=w=>1+w.reduce((a,b)=>a+b+1,0);let nodes=0;
function visit(q,w){
 const h=H(q);if(h>X)return;nodes++;
 if(!A.has(h)||order(w)<order(A.get(h)))A.set(h,w);
 visit(step(q,0),[...w,0]);
 for(let t=1;H(step(q,t))<=X;t++)visit(step(q,t),[...w,t]);
}
visit([1,0,0,0],[]);
for(let n=2;n<=2+Math.floor(Math.log2(X-1));n++)for(let j=0;j<1<<(n-2);j++){
 const w=((1<<(n-1))|j<<1).toString(2);let p=0,h=1,last=0;
 for(const x of w){const b=+x;if(!b)h+=p+last;p=2*p+b;last=b;}
 if(h<=X&&!B.has(h))B.set(h,w);
}
function prime(p){for(let d=2;d*d<=p;d++)if(p%d===0)return false;return p>1;}
const C=[0,0,0,0],D=[0,0,0,0];let first=null,firstNeither=null,mixed=0;
for(let p=3;p<=X;p+=2)if(prime(p)){
 C[(A.has(p)?2:0)+(B.has(p)?1:0)]++;
 if(7*p>X)continue;
 const a=A.has(p)&&A.has(7*p),b=B.has(p)&&B.has(7*p);
 D[(a?2:0)+(b?1:0)]++;
 if(!a&&!b&&(A.has(p)||B.has(p))&&(A.has(7*p)||B.has(7*p)))mixed++;
 if(a&&!b)first??=p;
 if(a&&!B.has(p)&&!B.has(7*p))firstNeither??=p;
}
function direct(w){
 const n=order(w),N=1<<n;
 const out=Array.from({length:n},(_,i)=>(N-1)^((1<<(i+1))-1));
 let j=0;for(const t of w){const k=j+t+1;out[j]^=1<<k;out[k]^=1<<j;j=k;}
 const f=new Float64Array(N*n);for(let i=0;i<n;i++)f[(1<<i)*n+i]=1;
 for(let s=1;s<N;s++)for(let i=0;i<n;i++){const v=f[s*n+i];if(v)for(let z=out[i]&~s;z;z&=z-1){const b=z&-z;f[(s|b)*n+31-Math.clz32(b)]+=v;}}
 return f.slice(-n).reduce((a,b)=>a+b,0);
}
for(const p of [89,1871])for(const h of [p,7*p])if(direct(A.get(h))!==h)throw Error("direct replay");
if(nodes!==530100||String(C)!=="2928,2722,446,445"||String(D)!=="799,338,12,8"||first!==89||firstNeither!==1871)throw Error("exhaustive table");
return {nodes,primeCensus:C,pairCensus:D,mixed,first,firstNeither};
})());
```
