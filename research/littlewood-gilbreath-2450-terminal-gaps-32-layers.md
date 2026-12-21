# Thirty-two height layers certify 2,450 terminal Gilbreath gaps

Fix the same actual odd-prime ancestry through 80,420,113 as in the [2,008-gap certificate](https://github.com/eliottcassidy2000/math/blob/2d03ca04d615da26662a43d2ba54e0a256335a1a/research/littlewood-gilbreath-height-layers-1409-terminal-gaps.md). At cap 8,192 we now certify **2,450 arbitrary positive terminal half-gaps**, with no appended parity reads. The final added column stays binary from depth **4,691,686**, which is **833** before the old apex 4,692,519. The [original prime-2 wall transfer](https://github.com/eliottcassidy2000/math/blob/fefdf10d46b53e5f2164c14a1acc39a8fad03303/research/shannon-gilbreath-264-terminal-gaps-original-left-wall.md) gives leading 1 throughout the resulting extended triangle. All of this is a single anchored theorem for bounded synthetic appends, not a prime-gap bound or an infinite extrapolation.

Use intermediate heights 8,192−256ℓ for ℓ=0,…,31, then 1. A cell at one height starts its charge stopwatch only when its left predecessor already stays below that height and the cell itself already stays below the previous higher height. Above the target cap, each odd predecessor value causes at least one unit of decrease, since there is no reflection. Once both are at the target cap, absolute difference cannot exceed it. This is why a bound on a parity stream pays for a deterministic integer-height bound. No probabilistic independence or consistency among locally worst parity words is needed. Thirty-one layers charge 256 guaranteed odd ticks each, and the last charges 255.

| Appended column | Permanent binary depth |
|---:|---:|
| 1 | 16498 |
| 64 | 61507 |
| 256 | 226293 |
| 512 | 491099 |
| 1024 | 1242425 |
| 1536 | 2238021 |
| 2048 | 3512424 |
| 2400 | 4537637 |
| 2450 | 4691686 |

Stopping each replay window at the old apex gives 2,450 columns for this exact height plan. Failure of the next column in this ledger is not evidence of an actual failing append, since charging uses only odd lower bounds. The packed prefix-operator replay already matches the first 1,024 columns. The exact 32-layer replay below checks all nine identified timeline entries.

```js
const X=80420113,N=4692519,K=4096,B=8192,z=new Uint8Array((X>>1)+1);
z[0]=1;
for(let p=3;p*p<=X;p+=2)if(!z[p>>1])for(let q=p*p;q<=X;q+=2*p)z[q>>1]=1;
const E=new Uint8Array(N);let at=N,last=3,max=0;
for(let p=5;p<=X;p+=2)if(!z[p>>1]){
 const gap=(p-last)/2;max=Math.max(max,gap);E[--at]=gap&1;last=p;
}
if(at||last!==X||max!==110)throw Error("anchor");
for(let h=1;h<N;h*=2)for(let i=0;i<N;i+=2*h)
 for(let j=i+h;j<Math.min(i+2*h,N);j++)E[j]^=E[j-h];
function layer(prev,quota){
 let W=0n,t=0;const keep=(1n<<BigInt(K))-1n, steps=[];
 const adv=()=>{W=(W^(W<<1n)^BigInt(E[t]))&keep;t++};
 for(let j=0;j<prev.length&&t<N;j++){
  const ready=Math.max(16,prev[j]);
  while(t<ready)adv();if(t===N)break;
  let R=1<<Math.ceil(Math.log2(Math.max(1,j))),f=j,n=R,levels=[];
  while(n>1){levels.push({a:new Int32Array(n),b:new Int32Array(n),m:n>>1,free:f>(n>>1)});
   if(f>(n>>1))f-=n>>1;n>>=1}
  levels.push({a:new Int32Array(1),b:new Int32Array(1)});
  let A0=levels.at(-1),out=0,mask=j?1n<<BigInt(j-1):0n;
  while(out<quota&&t<N){
   if(!j)out+=E[t];
   else {
     let lane=t&(R-1),L=levels[0];(W&mask?L.a:L.b)[lane]++;
     for(let k=0;k+1<levels.length;k++){
       let {a,b,m,free}=levels[k],i=lane&(m-1),q=i+m,U=levels[k+1];
       if(free){U.a[i]=Math.min(a[i]+a[q],b[i]+b[q]);U.b[i]=Math.min(a[i]+b[q],b[i]+a[q]);}
       else {U.a[i]=a[i]+a[q];U.b[i]=b[i]+b[q];}lane=i;
     }
     out=f?Math.min(A0.a[0],A0.b[0]):A0.a[0];
   }
   adv();
  }
  if(out<quota)break; steps.push(t);
 }
 return steps;
}

let P=new Int32Array(K);
for(let l=1;l<=32;l++)P=layer(P,256-(l===32?1:0));
if(P.length!==2450)throw Error(P.length);
for(const [j,t] of [[1,16498],[64,61507],[256,226293],[512,491099],[1024,1242425],[1536,2238021],[2048,3512424],[2400,4537637],[2450,4691686]])if(P[j-1]!==t)throw Error([j,P[j-1],t]);
console.log(P.length,P.at(-1));
```