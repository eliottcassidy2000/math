# Corrected equal-64 Gilbreath replay: 2,693 terminal half-gaps

For the actual odd-prime ancestry through 80,420,113 and cap 8,192, an equal 64-layer plan (63 quotas of 128 then 127) certifies **2,693 arbitrary positive terminal half-gaps**. The last column becomes permanently binary at old depth **4,691,424**, 1,095 rows before the old apex, so the original prime-2 wall needs no appended parity reads. The separate normalized apex uses 64 appended parities. These are exact finite checks, not a new best over all schedules: the [uneven 118-layer plan](./nemenyi-gilbreath-2780-uneven-terminal-height-quotas.md) already certifies 2,780.

The result agrees between two implementations: an opposite-half packed prefix-XOR column sweep, and the corrected state-free local replay below. The earlier equal-64 figure 2,510 from the local implementation was withdrawn. Two independent fixtures isolate the mistakes:
- At distance j=1 and source 100, the legal reports are 0111 and 1000, so the charge is 1. The forward in-place loop for a factor (1+z^h) is not multiplication by that factor: it also consumes already-updated coefficients. Use descending indices. Product of the factors selected by the low bits of −j then computes the truncated (1+z)^(-j) series.
- A natural-order heap pairs adjacent residues first, while the Pascal recursion pairs opposite halves first. Use bit reversal for every leaf, including initial zeros. For j=5 the valid baseline 000001111 has charge 1 (a Pascal adjustment is 100000000), but the unpermuted heap can report 2.

| Appended column | Permanent binary depth |
|---:|---:|
| 1 | 16498 |
| 64 | 46044 |
| 512 | 348092 |
| 1024 | 940386 |
| 1536 | 1794351 |
| 2048 | 2910339 |
| 2560 | 4288438 |
| 2693 | 4691424 |

As in the [32-layer certificate](./littlewood-gilbreath-2450-terminal-gaps-32-layers.md), each cap is permanent because each update subtracts its predecessor on the still-too-high region, and the cap sublevel is then closed under differences. This replay does not use the stronger non-restarting suffix rule.

```js
const X=80420113,N=4692519,K=4096;
const sieve=new Uint8Array((X>>1)+1),E=new Uint8Array(N);
sieve[0]=1;
for(let p=3;p*p<=X;p+=2)if(!sieve[p>>1])for(let q=p*p;q<=X;q+=2*p)sieve[q>>1]=1;
let at=N,last=3,max=0;
for(let p=5;p<=X;p+=2)if(!sieve[p>>1]){
 const gap=(p-last)/2;max=Math.max(max,gap);E[--at]=gap&1;last=p;
}
if(at||last!==X||max!==110)throw Error("anchor");
for(let h=1;h<N;h*=2)for(let i=0;i<N;i+=2*h)
 for(let j=i+h;j<Math.min(i+2*h,N);j++)E[j]^=E[j-h];
const banks=[];
function tpl(j){
 if(banks[j])return banks[j];
 const R=1<<Math.ceil(Math.log2(j)), a=new Uint16Array(2*R),b=a.slice(),free=new Uint8Array(Math.log2(R));
 let f=j;
 for(let k=0,z=R;z>1;k++,z>>=1){free[k]=f>(z>>1);if(free[k])f-=z>>1;}
 const rev=new Uint16Array(R);for(let i=1;i<R;i++)rev[i]=(rev[i>>1]>>1)|((i&1)*(R>>1));for(let i=0;i<j;i++)b[R+rev[i]]=1;
 for(let k=0,h=R;h>1;k++,h>>=1)
  for(let i=h>>1;i<h;i++)pull(a,b,i,free[k]);
 return banks[j]={R,a,b,free,rev};
}
function pull(a,b,i,free){
 const u=i*2,v=u+1;
 if(free){a[i]=Math.min(a[u]+a[v],b[u]+b[v]);b[i]=Math.min(a[u]+b[v],b[u]+a[v]);}
 else {a[i]=a[u]+a[v];b[i]=b[u]+b[v];}
}
function layer(prev,quota){
 const steps=[];let t=0;
 for(let j=0;j<prev.length&&t<N;j++){
  const ready=Math.max(16,prev[j],t);t=ready;
  if(!j){let b=0;while(t<N&&b<quota)b+=E[t++];if(b<quota)break;steps.push(t);continue;}
  const U=N-ready-j;if(U<=0)break;
  const {R,a:at,b:bt,free,rev}=tpl(j),a=at.slice(),b=bt.slice();
  let out=0,s=0,limit=0,report;t+=j;
  while(t<N&&out<quota){
   if(s===limit){
    limit=Math.min(U,limit*2||Math.max(2*quota+96,256));
    report=E.slice(ready,ready+limit);
    for(let h=1;h<limit;h*=2)if(((-j)&h)!==0)for(let k=limit-1;k>=h;k--)report[k]^=report[k-h];
   }
   let i=R+rev[(s+j)&(R-1)];(report[s]?a:b)[i]++;s++;t++;
   for(let k=0;i>1;k++){i>>=1;pull(a,b,i,free[k]);}
   out=Math.min(a[1],b[1]);
  }
  if(out<quota)break;steps.push(t);
 }
 return steps;
}
let T=new Int32Array(K);
for(let l=1;l<=64;l++)T=layer(T,128-(l===64?1:0));
if(T.length!==2693)throw Error(T.length);
for(const [j,t] of [[1,16498],[64,46044],[512,348092],[1024,940386],[1536,1794351],[2048,2910339],[2560,4288438],[2693,4691424]])if(T[j-1]!==t)throw Error([j,T[j-1],t]);
console.log(T.length,T.at(-1));
```