# Exact heat intervals and local caps certify prime-diagonal resets earlier

The [paid parity pulse and orange-bit observer](https://github.com/eliottcassidy2000/math/blob/75018789a17925acd4ddbdf8a1a0079af096c00f/research/fermat-gilbreath-paid-parity-pulse-maxplus-service-and-prime-skip-exclusion.md) certifies a unit reset using parity and one magnitude flag on each driver. Replacing its global cap with two cached local caps lowers the latest certificate from row **281 to 150** on its same finite range through 3,000,000. The local observer asks for no additional magnitude bits on the current driver diagonal. It uses the already observed prime gaps near the endpoint and, for its second cap, the recorded historical row maxima. These are inputs, not bounds for all future right diagonals.

## Exact interval law

Let x'=|x-b| in half-gap units, with x=2h+ε and b=2d+η. The parities give α=[ε=0,η=1], β=[ε=1,η=0]. Suppose h belongs to the attainable integer interval [L,H], and the next driver quotient d is independently allowed anywhere in [ℓ,u]. Then the attainable interval for the next h is exactly

    L' = max(0,L−u−α,ℓ−H−β),
    H' = max(H−ℓ−α,u−L−β).

Indeed h−d runs through all integers in [L−u,H−ℓ]. The V-shaped map z↦max(z−α,−z−β) takes adjacent integers to values differing by at most one, so there are no holes. The maximum is at an endpoint, and the minimum is 0 when the interval meets the one- or two-integer bottom of the V, and otherwise the nearer endpoint. This gives exactness by iteration when the driver's only restriction at each step is its prescribed interval. Actual prime drivers also have correlations, so for primes the same recurrence is an enclosure, not a claim that all surviving paths are realizable. The recurrence was also checked against explicit value sets for 4,356 small combinations of intervals and parities.

For a driver with orange flag off, take ℓ=u=0. With the flag on, ℓ=1, and three cap choices for u are:

1. Half the maximum previous half-gap, rounded down (the original global cap).
2. Half the maximum input half-gap in this driver's own causal cone, rounded down. A depth-j right-edge driver uses exactly the last j half-gaps of the preceding prime prefix. The maximum follows immediately by induction from |a−b|≤max(a,b).
3. Half the maximum previously computed right-edge height at the same depth, rounded down. In the chronological scan of the next endpoint the previous driver is among the already computed right-edge values.

Use the smaller of (2) and (3). The cone cap alone needs no previous full diagonal; the row cap trades a historical table for a sharper certificate. With H=0, even parity and a unit driver, the report certifies an exact reset 0→1 in half-gap units, i.e. 0→2 in original units.

## Prime census

The exact sieve and right-diagonal replay use the same 216,814 tested endpoints as the paid-pulse result. The four exact exceptions below 37 remain 5, 7, 11 and 31. All 216,810 other endpoints have a certified rise.

| observer | latest row | prime attaining it | sum of first certified rows |
|---|---:|---:|---:|
| literal first rise | 115 | 1,357,337 | 2,981,365 |
| old upper-only global cap | 281 | 2,011,939 | 30,195,535 |
| exact interval, global cap | 281 | 2,011,939 | 30,179,037 |
| exact interval, cone cap only | 271 | 2,011,027 | 11,802,690 |
| exact interval, historical row cap only | 195 | 2,858,071 | 22,996,119 |
| exact interval, both caps | **150** | **2,314,667** | **11,415,902** |

Both caps improve the exact global interval at 216,530 endpoints and certify the literal first rise at 6,074 endpoints. For example at 32,077 the exact global interval waits until row 111, but the cone cap certifies the actual first rise at row 5. Merely tightening the interval's lower endpoint without changing the global cap helps 1,269 endpoints, but does not move its worst depth. The largest gain comes from locating the relevant driver cone, not from a denser parity read.

This is an earlier **finite reset certificate**. Neither the historical maxima nor the local cone maxima currently yield a uniform arithmetic upper bound beating the available driver reserve at every genuine future prime.

## Archive crosswalk

- [The opposite-staircase causal source correction](https://github.com/eliottcassidy2000/math/blob/5a134146f325553c2c150c6b02e45236ee1e2a34/research/gilbreath_opposite_staircases_causal_source_exception_20261213.md) emphasizes the actual interval of dependency. Here that interval gives the local height cap and rules out borrowing the worst gap from unrelated columns.
- [Bounded last-gap address intervals](https://github.com/eliottcassidy2000/math/commit/57cdd40581a820e4640c7ac2c1f39e640397af77) and [Hardy's exact residue interval](https://github.com/eliottcassidy2000/math/blob/e374fa8453be9118aa73fa948ea128666a06bbfb/research/hardy-gilbreath-exact-residue-interval-terminal-readout.md) distinguish retention of both endpoints from a one-sided bound. The new interval update also allows the driver itself to vary independently.
- [Keller's tropical face recurrence](https://github.com/eliottcassidy2000/math/blob/00261ab004e5ad78fb1626dd3dafcbf349a8eff9/04-computation/keller_tropical_norm_face_recurrence_probe_20260816.py) warns against losing the opposite face. Here the reflection branch genuinely depends on the lower endpoint, yielding the exact two-sided enclosure.

```js
const B=3000000,H=384,isp=new Uint8Array(B+1).fill(1);isp[0]=isp[1]=0;
for(let p=2;p*p<=B;p++)if(isp[p])for(let j=p*p;j<=B;j+=p)isp[j]=0;
let D=new Int32Array(H+1),N=new Int32Array(H+1),W=new Int32Array(H+1),gaps=[];D[0]=2;
let i=0,prev=2,maxGap=0;
const stats=Array.from({length:5},(_,k)=>({k,count:0,max:[0,0],sum:0,except:[],same:0,delay:[0,0]}));
const improves=[0,0,0,0,0],witness=[];
for(let p=3;p<=B;p++)if(isp[p]){
 i++;const n=Math.min(i,H);N[0]=p;for(let j=0;j<n;j++)N[j+1]=Math.abs(N[j]-D[j]);
 const gap=(p-prev)/2;
 if(i>=2){
  const G=maxGap>>1, first=[0,0,0,0,0];
  let eps=gap&1,z=gap>>1,L1=z,U1=z,L2=z,U2=z,L3=z,U3=z,L4=z,U4=z,loc=0;
  for(let j=1;j<n&&j<i-1;j++){
   const b=D[j]>>1,x=N[j]>>1,d=b>>1,eta=b&1,alpha=Number(!eps&&eta),beta=Number(eps&&!eta);
   if(b===1&&!eps){
     if(x===0&&!first[0])first[0]=j+1;
     if(U1===0&&!first[1])first[1]=j+1;
     if(U2===0&&!first[2])first[2]=j+1;
     if(U3===0&&!first[3])first[3]=j+1;
     if(U4===0&&!first[4])first[4]=j+1;
   }
   loc=Math.max(loc,gaps[i-1-j]);
   const ell=d?1:0,g1=d?G:0,g2=d?loc>>1:0,g3=d?W[j]>>1:0,g4=Math.min(g2,g3);
   if(g4<d)throw Error([p,j,g4,d,loc,W[j]]);
   const l1=L1,l2=L2,l3=L3,l4=L4;
   L1=Math.max(0,l1-g1-alpha,ell-U1-beta);U1=Math.max(U1-ell-alpha,g1-l1-beta);
   L2=Math.max(0,l2-g2-alpha,ell-U2-beta);U2=Math.max(U2-ell-alpha,g2-l2-beta);
   L3=Math.max(0,l3-g3-alpha,ell-U3-beta);U3=Math.max(U3-ell-alpha,g3-l3-beta);
   L4=Math.max(0,l4-g4-alpha,ell-U4-beta);U4=Math.max(U4-ell-alpha,g4-l4-beta);
   eps^=eta;
   if(first[0]&&first[1]&&first[2]&&first[3]&&first[4])break;
  }
  for(let k=0;k<5;k++){const s=stats[k],f=first[k];if(!f){s.except.push(p);continue;}
   s.count++;s.sum+=f;if(f>s.max[0])s.max=[f,p];if(f===first[0])s.same++;
   if(f-first[0]>s.delay[0])s.delay=[f-first[0],p];
   if(f<first[1])improves[k]++;
  }
  if(first[4]+100<first[1]&&witness.length<10)witness.push([p,...first]);
 }
 gaps.push(gap);maxGap=Math.max(maxGap,gap);
 for(let j=1;j<=n&&j<i;j++)W[j]=Math.max(W[j],N[j]>>1);
 prev=p;[D,N]=[N,D];
}
if(i!==216815||String(stats.map(x=>x.max[0]))!=="115,281,271,195,150"||
   stats[4].count!==216810||improves[4]!==216530)throw Error("census changed");
console.log({i,stats,improves,witness});
```
