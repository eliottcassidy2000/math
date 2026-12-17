# Two allowed exceptions in the final 1,024 Pascal outputs

The [one- and two-outlier decoder](https://github.com/eliottcassidy2000/math/blob/822a5f47ff66543fe6682766c54aa1ab85281a22/research/gilbreath-parity-band-allow-one-or-two-outliers.md) gives an exact general algorithm and a one-outlier prime census. Here is the exact **two**-outlier census for the final dyadic band [1024,2048), on every eligible consecutive-prime prefix through **1,000,000**.

| Allowed exceptions | Minimum raw parity edits | First ending prime |
|---:|---:|---:|
| 0 | 455 | 406,559 |
| 1 | 434 | 993,893 |
| 2 | 409 | 993,913 |

At the two-exception minimizer the exact monochromatic cost is 463 and the best one-exception cost is 437. The two named depths are **1,094 and 1,552**, with low addresses 70 and 528. This endpoint and pair are unique at cost 409 in the census. The measured savings do not establish an infinite threshold or a wall height bound.

## Direct pruning in the final band

Let P=1024, let v_z be the XOR of the raw bits at z and P+z, counted backwards from the endpoint, and let w_z=2v_z−1 except w_0=0. The zero weight is the one raw coordinate that can absorb the common color. After inverting the low Pascal transform, a single desired exceptional output at depth P+u toggles the lane target at all z containing u. The cost of the zero-exception target is D=Σ_(z>0)v_z. Define the integer superset sums

    F(u) = Σ_(z containing u) w_z.

Selecting one exception saves F(u); selecting two distinct ones u,j saves F(u)+F(j)−2F(u OR j). The intersection of the two upsets is exactly the upset at their union, and toggling twice cancels there. Each lane disagreement can be fixed with exactly one raw flip, independently across lanes. At the winning endpoint the three terms use F(70)=4, F(528)=26, and F(598)=−12: their overlap makes the total saving 54, not 30.

For each union t let M(t)=max_(u⊆t) F(u), obtained by an ordinary max-subset transform. No pair at that union can save more than 2(M(t)−F(t)); after naming u one can replace the first M(t) by F(u). A global first pass also bounds savings by 2(max F−min F). Test a branch only if that bound can match the best current edit cost. All these bounds are optimistic, so none removes a potential improving pair or a tie. For survivors enumerate j=(t XOR u) OR z for z⊆u, retaining j>u to count each unordered pair once. The one-outlier 434 witness is a valid initial upper bound for the two-outlier search. The same scan rechecks the one-outlier cost without pruning it.

The census inspects 76,449 eligible endpoints. After the global and union checks it evaluates 2,619,265 potentially competitive unordered pairs, not every pair at every endpoint. As an independent small check, compare the pruned algorithm with direct physical target toggling for all 276 tapes in widths 2, 4, and 8.

```js
console.log((()=>{
let checked=0;
for(const P of [2,4,8])for(let w=0;w<1<<P;w++){
 const F=Array(P).fill(0),M=[],v=Array.from({length:P},(_,i)=>w>>i&1);
 const D=v.slice(1).reduce((a,b)=>a+b,0);
 for(let u=0;u<P;u++)for(let z=1;z<P;z++)if((z&u)===u)F[u]+=2*v[z]-1;
 for(let t=0;t<P;t++)M[t]=Math.max(...F.filter((_,u)=>(u&t)===u));
 let best=D-Math.max(0,M[P-1]),truth=D;
 for(let u=-1;u<P;u++)for(let j=u+1;j<P;j++){
  let cost=0;for(let z=1;z<P;z++)cost+=v[z]^Number(u>=0&&(z&u)===u)^Number((z&j)===j);
  truth=Math.min(truth,cost);
 }
 for(let t=0;t<P;t++)if(D-2*(M[t]-F[t])<=best)
  for(let u=t;;u=(u-1)&t){
   if(D-F[u]-M[t]+2*F[t]<=best)for(let z=u;;z=(z-1)&u){
    const j=(t^u)|z;if(j>u)best=Math.min(best,D-F[u]-F[j]+2*F[t]);
    if(!z)break;
   }
   if(!u)break;
  }
 if(best!==truth)throw Error([P,w,best,truth]);checked++;
}
return checked;
})())
```

```js
console.log((()=>{
function scan(B=1000000,P=1024){
 const sieve=new Uint8Array(B+1),g=[],p=[];
 for(let i=2;i*i<=B;i++)if(!sieve[i])for(let j=i*i;j<=B;j+=i)sieve[j]=1;
 for(let i=3,last=0;i<=B;i+=2)if(!sieve[i]){if(last){g.push(((i-last)>>1)&1);p.push(i)}last=i}
 const F=new Int16Array(P),M=new Int16Array(P);
 let best=[434,0,0,0,0,0], stats=[0,0,0],one=[P];
 for(let n=2*P-1;n<g.length;n++){
  let D=0;F[0]=0;
  for(let u=1;u<P;u++){const v=g[n-u]^g[n-P-u];D+=v;F[u]=2*v-1}
  for(let bit=1;bit<P;bit*=2)for(let t=0;t<P;t+=2*bit)for(let j=0;j<bit;j++)F[t+j]+=F[t+bit+j];
  let mx=0,mn=0,mxid=0;
  for(let u=0;u<P;u++){if(F[u]>mx){mx=F[u];mxid=u}if(F[u]<mn)mn=F[u]}
  if(D-mx<one[0])one=[D-mx,p[n],D,mxid];
  if(D-mx<=best[0]){if(D-mx<best[0]||!best[1])best=[D-mx,p[n],D,mxid,-1,0];best[5]++}
  if(D-2*(mx-mn)>best[0])continue;
  stats[0]++;M.set(F);
  for(let bit=1;bit<P;bit*=2)for(let t=0;t<P;t+=2*bit)for(let j=0;j<bit;j++)M[t+bit+j]=Math.max(M[t+bit+j],M[t+j]);
  for(let t=0;t<P;t++){
   if(D-2*(M[t]-F[t])>best[0])continue;
   stats[1]++;
   for(let u=t;;u=(u-1)&t){
    if(D-F[u]-M[t]+2*F[t]<=best[0]){
     const need=t^u;
     for(let z=u;;z=(z-1)&u){let w=need|z;
      if(w>u){
       stats[2]++;
       const cost=D-F[u]-F[w]+2*F[t];
       if(cost<=best[0]){if(cost<best[0]||!best[1])best=[cost,p[n],D,u,w,0];best[5]++}
      }
      if(!z)break;
     }
    }
    if(!u)break;
   }
  }
 }
 return {best,one,stats};
}
const got=scan();
if(JSON.stringify(got.best)!=="[409,993913,463,70,528,1]" ||
 JSON.stringify(got.one)!=="[434,993893,464,528]")throw Error(JSON.stringify(got));
return got;
})())
```
