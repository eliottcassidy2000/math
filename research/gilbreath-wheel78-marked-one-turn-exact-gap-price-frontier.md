# One turn of the 13-wheel: the full gap-count versus 78-use frontier

The [one-new-gap wheel threshold](https://github.com/eliottcassidy2000/math/blob/47b76bc8aced6def1f4fe6f302d446f32df74d1e/research/gilbreath-one-new-gap-wheel-thresholds-through-nineteen.md) gives 78 as the first single letter that works on 5·7·11·13. The [marked shortest return census](https://github.com/eliottcassidy2000/math/blob/d836b96e02f88cb6b67b5a95924e2125bb10494c/research/gilbreath-wheel-single-letter-collar-30-and-level-13-tradeoff.md) finds a shortest such return of 618 gaps. Minimizing the number of large gaps is a different objective. Here is the exact tradeoff for a *one-turn* return after the marked 4, including the required first 6.

Divide gaps by 6 after the initial 4, so the wheel has period M=5005 and the steps are 1,2,13. For a one-turn word let k count uses of step 13 (raw gap 78), and let l count all its steps including the marked first step 1. The entire Pareto frontier is:
```
k=314,315     : l = 848 − 7(k−314);
316≤k≤352     : l = 2730 − 6k.
```
No one-turn word uses fewer than 314 long gaps. No one-turn word is shorter than 618 gaps, and a shortest one uses 352 long gaps. The phase normalized to 1 attains **every** point on the frontier and is compatible with the initial 4. Among allowable marked phases, 612 return in one turn; 557 can attain 314 long gaps (not necessarily at the optimal length), and the other 55 require at least 315.

So removing the first 36 long gaps from a shortest path costs exactly six additional gaps each, and removing the last two costs seven each. Equivalently for an objective l+λk with λ≥0, the only phase changes in the optimal counts happen at λ=6 and λ=7. At those thresholds every intermediate listed point on the respective segment ties. No claim is made that the same frontier holds per turn for multi-turn cycles or that any word is realized by consecutive primes.

## Certificate with a small nonnegative slack register

Fix a starting phase x and lift one turn onto positions 0,...,M. Calculate backwards R(i), the minimum number of long gaps needed from i to M. The first position is fixed to i=1 by the marked 6. On an edge i→j with long-gap bit e, its reduced cost is e+R(j)−R(i)≥0. The sum of reduced costs along an entire path is exactly k−R(1). Thus in the forward length minimization we only keep this nonnegative slack up to 352−R(1), at most 38. This retains every relevant path without recording its large raw count at each state. The ordinary length-only recurrence separately excludes any shorter word with more than 352 long gaps.

```js
function frontier(){const P=[5,7,11,13],M=5005, ok=Uint8Array.from({length:M},(_,i)=>P.every(p=>i%p)),S=[1,2,13],MAX=352,H=65535,W=39;
let inv=1;while(6*inv%M!==1)inv++;const shift=4*inv%M,rem=new Uint16Array(M+1),legal=new Uint8Array(M+1),dist=new Uint16Array((M+1)*W),out=new Uint16Array(MAX+1).fill(H),at=new Int32Array(MAX+1).fill(-1);let phases=0,n314=0,n315=0;
for(let x=0;x<M;x++)if(ok[x]&&ok[(x+M-shift)%M]&&ok[(x+1)%M]){
 for(let i=0;i<=M;i++)legal[i]=ok[(x+i)%M];rem.fill(H);rem[M]=0;
 for(let i=M-1;i>=1;i--)if(legal[i])for(const s of S)if(i+s<=M&&rem[i+s]<H)rem[i]=Math.min(rem[i],rem[i+s]+ +(s===13));
 const b=rem[1];if(b===H)continue;if(b!==314&&b!==315)throw Error("phase count");phases++;if(b===314)n314++;else n315++;
 const D=MAX-b;dist.fill(H);dist[W]=1;
 for(let i=1;i<M;i++)if(rem[i]<H)for(const s of S)if(i+s<=M&&rem[i+s]<H){
  const j=i+s,d=+(s===13)+rem[j]-rem[i];if(d<0)throw Error("negative slack");
  for(let t=0;t+d<=D;t++){const y=dist[i*W+t];if(y!==H&&y+1<dist[j*W+t+d])dist[j*W+t+d]=y+1;}}
 for(let t=0;t<=D;t++){const y=dist[M*W+t];if(y<out[b+t]){out[b+t]=y;at[b+t]=x;}}
}
return {phases,n314,n315,rows:Array.from(out).slice(314).map((l,i)=>[314+i,l,at[314+i]])};}
function weighted(lambda,preferHigh=false){
 const P=[5,7,11,13],M=5005,ok=Array.from({length:M},(_,i)=>P.every(p=>i%p)),v=new Int32Array(M+1),n=new Int32Array(M+1),S=[1,2,13],H=1e8;let inv=1;while(6*inv%M!==1)inv++;const shift=4*inv%M;
 let best=null;
 for(let x=0;x<M;x++)if(ok[x]&&ok[(x+M-shift)%M]&&ok[(x+1)%M]){
  v.fill(H);n.fill(0);v[1]=1;
  for(let i=1;i<M;i++)if(v[i]<H)for(const s of S)if(i+s<=M&&ok[(x+i+s)%M]){
   const W=v[i]+1+(s===13?lambda:0), N=n[i]+(s===13);
   if(W<v[i+s]||W===v[i+s]&&(preferHigh?N>n[i+s]:N<n[i+s])){v[i+s]=W;n[i+s]=N;}
  }
  if(v[M]<H&&(!best||v[M]<best[0]||v[M]===best[0]&&(preferHigh?n[M]>best[1]:n[M]<best[1])))best=[v[M],n[M],x];
 }
 return best;
}
const z=frontier();
if(z.phases!==612||z.n314!==557||z.n315!==55)throw Error("returning phases");
for(const [k,l,x] of z.rows)
 if(x!==1||l!==(k<316?848-7*(k-314):2730-6*k))throw Error([k,l,x]);
if(JSON.stringify(weighted(0))!=="[618,352,1]")throw Error("unrestricted length");
if(JSON.stringify(weighted(0,true))!=="[618,352,1]")throw Error("fastest ties");
```

The two cost marks serve different goals: speed around the residue wheel and frequency of the one exceptional gap. Neither controls a companion wall fold without additional integer information.
