# Sixty-four restarted layers certify 2,510 terminal half-gaps

On the actual prime ancestry from 3 through **80,420,113**, every choice of **2,510** positive synthetic terminal half-gaps at most 8,192 preserves an all-one original prime-2 wall. No appended parity is read. The last appended column is permanently binary from depth **4,689,592**, which is **2,927** before the old apex 4,692,519. This improves the [32-layer 2,450-gap replay](./littlewood-gilbreath-2450-terminal-gaps-32-layers.md). The wall conclusion uses the same [wall transfer](./shannon-gilbreath-264-terminal-gaps-original-left-wall.md); it is not an infinite prime-gap bound.

The caps are 8192−128l for l=0,...,63 and 1 for the final cap. The left boundary is binary from depth 16 as in the preceding replay. For a single launch, only the source bits local to the window are used. By the [restart theorem](./littlewood-gilbreath-pascal-charging-window-state-free-restart.md), the first j report bits can be set to zero for the baseline at distance j. After those j zeros, the rest of the baseline is the source series times (1+z)^(-j) over F2. The binary digits of the two's-complement integer -j give precisely the active factors (1+z^(2^h)) in every finite truncation (the usual characteristic-two binomial identity). Pascal homogeneous reports are cyclic modulo the next power of two, so relative lane labels give the same minima. The repeated initial all-zero charge tree is cached rather than regenerated for each height.

The corresponding recovered depths at columns 1, 64, 1024 and 2048 are 16498, 46144, 1002340 and 3250353. After layers 8, 16, 24, 32, 40, 48, 56 and 64 the replay widths are respectively 2566, 2558, 2550, 2542, 2534, 2526, 2518 and 2510. These are outcomes of the chosen schedule, not optimality statements. This uses the ordinary layer recurrence; the separate [suffix ledger](./gauss-gilbreath-suffix-charge-overlapping-height-ledger.md) is not needed or credited with the numerical gain.

## Separate normalized readout

The normalized half-gap apex has depth 4,695,028. Its linear parity contains precisely **128** of the 2,510 appended parities: use one-based i satisfying `((4692519+i-1) & ~4695028)==0`. The first two are 1498 and 1502; the last two are 2506 and 2510. This is a different observation from the actual prime-2 wall, which needs no appended read.

## Replay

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
 for(let i=R;i<R+j;i++)b[i]=1;
 for(let k=0,h=R;h>1;k++,h>>=1)
  for(let i=h>>1;i<h;i++)pull(a,b,i,free[k]);
 return banks[j]={R,a,b,free};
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
  const {R,a:at,b:bt,free}=tpl(j),a=at.slice(),b=bt.slice();
  let out=0,s=0,limit=0,report;t+=j;
  while(t<N&&out<quota){
   if(s===limit){
    limit=Math.min(U,limit*2||Math.max(2*quota+96,256));
    report=E.slice(ready,ready+limit);
    for(let h=1;h<limit;h*=2)if(((-j)&h)!==0)for(let k=h;k<limit;k++)report[k]^=report[k-h];
   }
   let i=R+((s+j)&(R-1));(report[s]?a:b)[i]++;s++;t++;
   for(let k=0;i>1;k++){i>>=1;pull(a,b,i,free[k]);}
   out=Math.min(a[1],b[1]);
  }
  if(out<quota)break;steps.push(t);
 }
 return steps;
}
let T=new Int32Array(K);
for(let l=1;l<=64;l++){
 T=layer(T,128-(l===64?1:0));
 if(l%8===0)console.log(l,T.length,T.at(-1));
}

if(T.length!==2510||T.at(-1)!==4689592||T[0]!==16498||T[63]!==46144||T[1023]!==1002340||T[2047]!==3250353)
 throw Error("unexpected schedule");
```

The unsigned counters in the tree only add nonnegative counts or take minima. If any fixed-width counter did wrap, this could only lower the asserted charge, never manufacture a higher one. The source and witness are integer computations.
