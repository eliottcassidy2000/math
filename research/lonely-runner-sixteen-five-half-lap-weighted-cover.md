# Five half-laps sharpen the sixteen-runner product fence

**Result.** In the zero-axis region with second-largest normalized speed at most 3/5, the ellipsoid shape factor of a counterexample is below **0.4419** (previous integer-pocket bound: 0.4434). The two other ellipsoid regions retain their stronger published bounds. With the same flag-theorem assumptions on lower cases, the log of the speed product is below **495.177**. The gate count remains 92: the new product cap is still larger than the divisor using only 91 of those primes.

## Why the five marks work together

Use the [integer-pocket fence](https://github.com/eliottcassidy2000/math/blob/316eda150006b32481c8460f21c0e0fcb8c7aa1e/research/lonely-runner-sixteen-first-lap-integer-pocket-fence.md). Normalize by the largest speed M, write the extreme slower speeds as l and u, and work in time x=Mt. A counterexample needs either l<u/15 (empty first-lap interval), or u>15/(16j+1) and l<1/(16j−1) for some positive integer j. Also l<u/(15−2u). Since u≤3/5, j=1 is impossible; j≥22 is safely relaxed to l≤1/351.

At x=13/2,17/2,19/2,21/2,23/2, the fastest runner is safe. Accordingly a counterexample has to **cover all five marks by other runners' bad intervals**. A single middle speed may cover several marks; solving five independent one-time tests would lose precisely this coupling. This is the [height-volume envelope](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/height-volume-envelope/README.md) applied after more of the slice data have been retained. The mark choice differs from the [physical dyadic grid](https://github.com/eliottcassidy2000/math/blob/8c9ec13e210c02907e91684affc4d897dd8b6f41/research/lonely-runner-dyadic-actual-phase-two-guard-simultaneous-drop.md): here fast safety holds for every M, but one gets no automatic safety for high-valuation slow runners.

Partition [0,3/5] at rational transitions (k±1/16)/x and the pocket endpoints. In each open bin the five bad bits are constant. Using either adjacent interior mask at a boundary is safe for this relaxation: badness is strict, so a bit that is really bad at the boundary remains bad in both adjacent interiors. Each candidate pair of endpoint bins has an upper product weight from the surviving first-lap branches, by maximizing each coordinate in its clipped interval independently. Its twelve intermediate speeds must lie in bins between the two endpoint bins. Subtract marks already covered by the endpoint masks, then find the maximum-weight cover of the residual mask by intermediate bins.

For a bin I, its upper weight is the maximum of (φ(v)/φ(1/14))^15 on I, where φ(v)=v^(1/15)/(1+v). The maximizer is the clipping of 1/14 to I, so the weight is rational and is at most 1. In the cover program, select each bin at most once: repeated uses cannot add bits or improve the product, even if the actual configuration has more than one runner in that bin. Allowing an unlimited number of distinct intermediate bins, and filling unused coordinate factors with 1, can only increase the bound. Each step in the program rounds **up**. The replay has 98 bins and gives scaled upper weight 237672908083137499 out of 10^18. Multiplying by the unrestricted prefactor gives R≤0.441860600 (rounded up).

The two regions not treated by the cover use the existing original-ellipsoid weight inequalities [here](https://github.com/eliottcassidy2000/math/blob/b6a283de0051bb25dabb5071b15b439d476929ab/research/lonely-runner-sixteen-remove-ellipsoid-extremizers-first-lap.md); their exact bounds are checked below. The new result is a necessary-condition fence, not a proof of the sixteen-runner case. It does not establish any of the prime divisibilities.

## Exact replay (standalone JavaScript)

```js
const cmp=([a,b],[c,d])=>a*d-c*b;
const min=(a,b)=>cmp(a,b)<0n?a:b,max=(a,b)=>cmp(a,b)>0n?a:b;
const mid=([a,b],[c,d])=>[a*d+b*c,2n*b*d];
const S=10n**18n, p=[1n,14n], bot=[0n,1n], top=[3n,5n];
const xs=[13n,17n,19n,21n,23n];
const full=(1<<xs.length)-1;
const raw=([a,b])=>[a*b**14n,(a+b)**15n];
const [pn,pd]=raw(p);
function score(lo,hi){const [n,d]=raw(max(lo,min(p,hi)));return (S*n*pd+d*pn-1n)/(d*pn);}
const bounds=[bot,top,p];
for(const x of xs)for(let j=0n;j<=x;j++)for(const t of [-1n,1n]){
 const z=[16n*j+t,8n*x];if(cmp(bot,z)<0n&&cmp(z,top)<0n)bounds.push(z);
}
const pockets=Array.from({length:20},(_,i)=>BigInt(i+2)).map(j=>[[15n,16n*j+1n],[1n,16n*j-1n]]);
pockets.push([bot,[1n,351n]]);
for(const [ulo,lhi] of pockets) bounds.push(ulo,lhi);
bounds.sort((a,b)=>Number(cmp(a,b)));
const edges=bounds.filter((z,i)=>!i||cmp(z,bounds[i-1])!==0n);
const bins=edges.slice(1).map((hi,i)=>{
 const lo=edges[i], [a,b]=mid(lo,hi);
 let mask=0;xs.forEach((x,j)=>{let r=(x*a)%(2n*b);if(8n*(r<2n*b-r?r:2n*b-r)<b)mask|=1<<j;});
 return {lo,hi,mask,w:score(lo,hi)};
});
const times=(a,b)=>(a*b+S-1n)/S;
let best=0n,witness,examined=0;
for(let i=0;i<bins.length;i++)for(let j=i;j<bins.length;j++){
 const l=bins[i],u=bins[j];
 let [a,b]=u.hi;
 if(cmp(l.lo,[a,15n*b-2n*a])>0n)continue;
 let end=0n;
 // Empty first lap: l <= u/15. Bounding each coordinate independently is safe.
 let h=min(l.hi,[a,15n*b]),v=max(u.lo,[15n*l.lo[0],l.lo[1]]);
 if(cmp(h,l.lo)>=0n&&cmp(v,u.hi)<=0n)end=times(score(l.lo,h),score(v,u.hi));
 for(const [v0,h0] of pockets){
   v=max(u.lo,v0);h=min(l.hi,h0);
   if(cmp(h,l.lo)>=0n&&cmp(v,u.hi)<=0n){
    const e=times(score(l.lo,h),score(v,u.hi));if(e>end)end=e;
   }
 }
 if(end<=best)continue;
 examined++;
 const target=full&~(l.mask|u.mask), dp=Array(full+1).fill(0n);dp[0]=S;
 for(let k=i;k<=j;k++){
   const {mask,w}=bins[k], ms=mask&target;
   if(!ms)continue;
   for(let m=target;;m=(m-1)&target){
     const val=times(dp[m],w);if(val>dp[m|ms])dp[m|ms]=val;if(!m)break;
   }
 }
 const result=times(end,dp[target]);
 if(result>best){best=result;witness=[i,j,target];}
}
const below=(n,d)=>best*15n**15n*pn**14n*d**15n<S*pd**14n*n**15n;
if (!below(4419n,10000n)) throw Error("shape cap");
const mul=([a,b],[c,d])=>[a*c,b*d],pow=([a,b],n)=>[a**BigInt(n),b**BigInt(n)];
const A=[807n,500n];
for(const H of [mul(mul([32n,23n],[49n,25n]),pow(A,13)),
  mul(mul([41n*23n+8n*23n+2n*41n,41n*23n],[43n*37n,25n*20n]),pow(A,12))])
  if(cmp(mul(H,pow([4419n,10000n],2)),[225n,1n])<=0n)throw Error("non-skew");
const Kinv=[12695029890685690413859209216000000000000n,233570089n];
const cap=mul(pow(Kinv,15),pow([4419n,150000n],30));
const isPrime=n=>{for(let j=2;j*j<=n;j++)if(n%j===0)return false;return n>=2;};
let P=720720n,k=0;
for(let j=17;j<=521;j++)if(isPrime(j)){
 P*=BigInt(j);k++;
 if((cmp(cap,[P*P,1n])<0n)!==(j===521))throw Error("gate");
}
if(k!==92||bins.length!==98||best!==237672908083137499n)throw Error("replay");

```
