# The cap-nine depth-two cutoff drops from 152 to 125

For consecutive primes starting above 19, if all input half-gaps are at most nine, then a zero-inclusive run of depth-two entries divisible by 3 has at most **125 cells**. Here depth zero is the half-gap row. This improves the prior [152-cell wheel bound](https://github.com/eliottcassidy2000/math/blob/876ec3a1edd7ce10b5995558afa008756169c903/research/hardy-gilbreath-depth-two-divisible-run-last-gap-wheel.md) without building the much larger wheel through 41. It is not asserted sharp and does not give a bound with the cap removed.

The last-gap congruence is |d−e|≡r mod 3 for every successive pair of gaps. The original wheel bounds the r=0 and r=2 paths by 62 and 40 gaps, so only r=1 matters here. On each connected set of unit sites under maximum step nine, a forward dynamic program retains the best path ending at site x with last gap d. Keep only components with a path of more than 115 gaps. No extension of the sieve can increase the maximum for any component that has already been dropped.

For a new test prime p, if a component already misses a residue mod p, retain it whole. Otherwise branch on which residue is forbidden, delete that class, and split at every new gap exceeding nine. This covers all valid actual prime blocks with sites above p: in half-gap coordinates, multiplication by two is invertible and divisibility by p forbids exactly one phase class. At each step normalize finite components by translation and reflection. Both preserve the last-gap test and permute the set of forbidden classes; they preserve coverage even if the retained shapes overlap. This is a finite component calculation, not a product-of-probabilities estimate. It also does not require a physical consecutive block to realize a finite-wheel path.

```
last prime       19   23   29   31   37   41
retained shapes  10   11    8   31   74   66
longest path    154  148  129  129  129  127
```
A depth-two run of L cells uses L+2 gaps, so the bound for starts above 41 is 125. Directly checking the starts 23, 29, 31, 37, 41 gives prefix lengths 1, 0, 3, 2, 1 cells respectively; for example, the first six gaps from 31 are 3,2,1,2,3,3, so the sixth gap breaks its r=1 prefix. These checks extend the bound to all starts above 19. The known [actual cap-nine witness](https://github.com/eliottcassidy2000/math/blob/578225d44559fac63e3bbd188fd7d187f93f829f/research/hardy-gilbreath-cap-eight-nine-deep-mod-three-scan.md) gives 13 at depth two; observed and admissible maxima remain distinct.

## Replay

```js
function wheel(T,P){
 const H=9,W=4849845,unit=new Uint8Array(W).fill(1);
 for(const p of [3,5,7,11,13,17,19])for(let i=0;i<W;i+=p)unit[i]=0;
 const ok=x=>unit[x%W];
 let cut=0,prev=-1;for(let x=0;x<W;x++)if(ok(x)){if(prev>=0&&x-prev>9){cut=x;break}prev=x}
 if(!cut)throw Error('missing cut');
 const E=Array.from({length:10},(_,d)=>Array.from({length:9},(_,i)=>i+1).filter(e=>Math.abs(d-e)%3===1));
 function hi(a){
  const M=a[a.length-1],map=new Int32Array(M+1),D=new Uint16Array(10*a.length);map.fill(-1);
  let high=0;
  for(let i=0;i<a.length;i++){
   const x=a[i];map[x]=i;
   for(let d=1;d<=9&&d<=x;d++){
    const u=map[x-d];if(u<0)continue;
    let b=1;
    for(const e of E[d]){const f=D[u*10+e];if(f&&f+1>b)b=f+1;}
    D[i*10+d]=b;if(b>high)high=b;
   }
  }return high;
 }
 function add(A,S){
  if(A.length<=T)return;
  const a=A.map(x=>x-A[0]),M=a[a.length-1];
  const f=a.join(),b=a.map((_,i)=>M-a[a.length-1-i]).join(), key=f<b?f:b;
  if(S.has(key))return;
  const h=hi(a);if(h>T)S.set(key,[a,h]);
 }
 let S=new Map,A=[],stats=[];
 for(let x=cut;x<cut+W;x++)if(ok(x)){
  if(A.length&&x-A[A.length-1]>H){add(A,S);A=[];}A.push(x);
 }
 add(A,S);
 const report=(p)=>[p,S.size,Array.from(S.values()).reduce((h,z)=>Math.max(h,z[1]),0)];
 stats.push(report(19));
 for(const p of P){
  const F=new Map;
  for(const [key,z] of S){
   const a=z[0]; let seen=new Set(a.map(x=>x%p));
   if(seen.size<p){F.set(key,z);continue;}
   for(let b=0;b<p;b++){
    let B=[];
    for(const v of a)if(v%p!==b){
     if(B.length&&v-B[B.length-1]>H){add(B,F);B=[];}B.push(v);
    }
    add(B,F);
   }
  }
  S=F;stats.push(report(p));if(S.size===0)break;
 }
 return stats;
}
const got=wheel(115,[23,29,31,37,41]);
if(JSON.stringify(got)!=="[[19,10,154],[23,11,148],[29,8,129],[31,31,129],[37,74,129],[41,66,127]]")throw Error(JSON.stringify(got));
```
