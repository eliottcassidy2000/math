# Four clean appends can separate the last omission from a minimal triple failure

Start at the true prime prefix ending 53. Omit **59, 71, 89**, retaining all other primes. The last omission is at 89, and the next four retained primes 97, 101, 103, 107 all have normalized bottom zero. Then at **109** the normalized bottom becomes **2**. None of the seven proper omission subsets fails anywhere through the same 18-position horizon.

At 109 the full cube in binary mask order (59 low bit, then 71, then 89) is (0,0,1,0,0,1,0,2). The signed mixed difference is 2, invisible modulo 2. This complements [Riemann's zero-integer-cubic witness](https://github.com/eliottcassidy2000/math/blob/a8a7b404109879f29796ebe4486c82d6e7e1dfb6/research/riemann-gilbreath-three-omissions-minimal-delayed-failures.md). The same minimal nonbinary event type can arise with either a vanishing or a nonvanishing integer mixed coefficient, and testing the parity projection alone cannot distinguish them. Here cube vertices all share the same *absolute prime endpoint* although their depths differ.

On the first 1,024 odd-prime prefixes, omit future rank 1 and any two ranks in 2..17, appending through original rank 18. Of 122,880 tapes, 572 fail; 11 are inclusion-minimal (all proper subsets safe), and only four tapes first fail **after** the first retained prime following their last omission. Three of these four are inclusion-minimal. The start-53 tape is the unique latest delay in this panel, measured by the four clean retained appends after the final omission. These are not violations on the complete prime tape.

The truncated replay is rigorous for the binary/nonbinary decision: once both old suffix and the incoming state at the truncation boundary are binary, preservation under absolute subtraction proves the unread tail binary. All branches check the boundary at every append. The small named witness also admits literal untruncated replay.

```js
const Q=1024,H=18,W=160,N=20000,S=new Uint8Array(N+1),P=[];
for(let i=3;i*i<=N;i+=2)if(!S[i])for(let j=i*i;j<=N;j+=2*i)S[j]=1;
for(let i=3;i<=N;i+=2)if(!S[i])P.push(i);
const A=new Uint16Array(W), B=A.slice(),out=[],del=[],minimal=[];
function app(C,l,x){let w=Math.min(l+1,W),last=0;for(let d=0;d<w;d++){let k=C[d];C[d]=x;if(x>1)last=d+1;x=Math.abs(x-k);}
if(w===W&&last===W)throw Error("unpaid");return l+1<=W?C[l]:0;}
let tot=0;
for(let n=0;n<Q;n++){if(n)app(A,n-1,(P[n]-P[n-1])/2);let cache=new Map;
 function test(mask){if(cache.has(mask))return cache.get(mask);
 B.set(A);let l=n,prev=0,hit=null,Z=[];
 for(let t=1;t<=H;t++)if(!(mask&(1<<t))){let g=(P[n+t]-P[n+prev])/2,x=app(B,l++,g);prev=t;if(x>1&&!hit)hit=[t,x];Z.push(x)}
 const r=[hit,Z];cache.set(mask,r);return r;}
 for(let j=2;j<H-1;j++)for(let k=j+1;k<H;k++){
  let m=2|(1<<j)|(1<<k),[hit,Z]=test(m);tot++;if(!hit)continue;
  let x={n,p:P[n],ix:[1,j,k],omit:[P[n+1],P[n+j],P[n+k]],hit,at:P[n+hit[0]],Z};
  out.push(x);
  if(hit[0]>k+1&&([1,j+1,k+1].every(t=>hit[0]!==t)))del.push(x);
  if([1,j,k].every(t=>!test(m^(1<<t))[0]) && [1,j,k].every(t=>!test(1<<t)[0]))minimal.push(x);
 }
}

if(tot!==122880||out.length!==572||minimal.length!==11||del.length!==4||
  del.filter(v=>minimal.includes(v)).length!==3)throw Error("census");
function apex(L){
 let a=L.slice(1).map((x,i)=>(x-L[i])/2);
 while(a.length>1)a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));
 return a[0];
}
const O=[59,71,89],V=P.filter(x=>x<=109);
const cube=Array.from({length:8},(_,m)=>apex(V.filter(x=>!O.some((v,i)=>v===x&&(m>>i&1)))));
if(cube.join()!=="0,0,1,0,0,1,0,2"||
  del.map(v=>v.hit[0]-v.ix[2]-1).sort().join()!=="1,1,1,4")throw Error("witness");
console.log({cube,del,minimal});
```
