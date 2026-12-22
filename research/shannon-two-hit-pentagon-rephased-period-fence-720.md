# Second pentagon phase orbit: every period below 720 still needs 19 guards

2026-12-22. Extends [Weil's fixed-phase period fence](https://github.com/eliottcassidy2000/math/blob/ddb27e5ba691c3c9a110b8aab5c50a79eabdb9c7/research/weil-two-hit-pentagon-unbounded-prime-period-fence.md), [Parmenides's two affine phase orbits](https://github.com/eliottcassidy2000/math/blob/a7f24c370ec39e81859e163e5d45e65dc735a57b/research/two-hit-pentagon-sharp-period-after-rephasing.md), and Hardy/Riemann's exact least-period guard census. The five prime labels are 5,151,13,41,7 with orders 4,15,12,20,3; retain their induced pentagon AND private phases, and require an irredundant complete distinct-prime cover with no third hit. The two phase orbits can be represented by (0,0,3,11,1) and (0,0,6,14,1). Here we extend the SECOND orbit beyond the least period360.

Every period is a multiple of60. Below360 both orbits are impossible by Parmenides/Erdős. At 360 both require at least19 total by the independent integer searches (Hardy strengthens the second to21). For periods 420,480,540,600,660, the original five leave 22L/60 holes.

## New exact exclusion
All added prime order capacities are upper bounds without restriction of prime size. Generate Φ_d(2) for d|L; remove their small prime powers up to 2,000,000, count the exact order of each such prime modulo L, and bound residual labels per d by the largest k with 2,000,001^k≤residual. The crucial caps (including non-useful classes) are:
- 420: 2:1, 5:1, 7:1, 10:1, 14:1, 21:1, 28:2, 30:1, 35:2, 42:1, 60:2, 70:2, 84:2, 105:3, 140:2, 210:3, 420:5
- 480: 2:1, 5:1, 8:1, 10:1, 16:1, 24:1, 30:1, 32:1, 40:1, 48:2, 60:2, 80:1, 96:2, 120:1, 160:3, 240:3, 480:6
- 540: 2:1, 5:1, 9:1, 10:1, 18:1, 27:1, 30:1, 36:2, 45:2, 54:1, 60:2, 90:1, 108:2, 135:4, 180:3, 270:4, 540:7
- 600: 2:1, 5:1, 8:1, 10:1, 24:1, 25:2, 30:1, 40:1, 50:2, 60:2, 75:2, 100:3, 120:1, 150:1, 200:4, 300:4, 600:7
- 660: 2:1, 5:1, 10:1, 11:2, 22:1, 30:1, 33:1, 44:2, 55:3, 60:2, 66:2, 110:2, 132:2, 165:3, 220:3, 330:3, 660:8
A phase class is admissible if it does not hit any seed double hit, has at least one seed hole, and leaves each original guard a private phase. (In particular an added order2 class which covers every private phase of the 151 guard is excluded.) Any actual irredundant completion has a private originally-uncovered phase for each added guard. Thus all these restrictions and any monotone partial restriction are necessary.

Let top(K) be the sum of the K largest individual fresh-hole maxima, repeated no more than the available prime labels per order. This is an upper bound even though those maxima may not be simultaneously realized.

| period | holes | top(13) simple | stronger certificate |
|---:|---:|---:|---|
|420|154|134|even with all labels joint capacity≤138|
|480|176|185|at most157 with 13 additions|
|540|198|222|all 9,263 early-branch leaves miss by≥4|
|600|220|197|simple bound|
|660|242|172|simple bound (indeed total205)|

For 420 the one-copy group orders 7,10,14,21 can jointly cover at most40 old holes (at most28 with one and at most40 with two; three/four incompatible). All remaining prime labels together have capacity98, so no completion at any guard count.

For 480 orders 8 and10 are incompatible with each other after protecting old private phases; at most one, with maximum36 old holes. Other orders have total capacity143; at budget13, their largest capacities give at most125 (zero selected from group) or 121 (one selected, plus36 gives157). Thus a 13-addition cover is impossible.

For 540 enumerate all zero/one admissible phase choices of orders 9,10,18,27,30 in that order, testing each choice against currently double phases and all original private sets. There are exactly 10,555 nodes and 9,263 terminal leaves. At a leaf with b selected, recalculate for every other order the maximum number of still-uncovered holes attainable by a class compatible with the leaf. Repeat that maximum according to order cap, take the largest 13−b, and sum. The maximum of this bound minus the actual uncovered count is −4. No leaf survives. This is an exhaustive integer certificate and does not assume pairwise compatibility of all future guards.

Combining with Weil's bounds for the first orbit, **every period <720 needs ≥19 total guards at arbitrary pentagon phases of the five specified primes**. A 19-guard witness at 360 achieves equality. No global or arbitrary-pentagon-preset lower bound or smallest coefficient is claimed.

## Reproducible JS verifier (integer-only, no prime-bank cap)
```js
const sieveMax=2000000,N=sieveMax,isp=new Uint8Array(N+1),P=[];
for(let p=2;p<=N;p++)if(!isp[p]){P.push(p);if(p*p<=N)for(let i=p*p;i<=N;i+=p)isp[i]=1;}
function pow(a,e,m){let r=1;while(e){if(e&1)r=r*a%m;a=a*a%m;e>>=1}return r}
const seeds=[4,15,12,20,3],ph=[0,0,6,14,1];
function capacity(L){let ds=Array.from({length:L},(_,i)=>i+1).filter(d=>L%d===0),phi={},cap={};for(let d of ds){let x=(1n<<BigInt(d))-1n;for(let e of ds){if(e>=d)break;if(d%e===0)x/=phi[e]}phi[d]=x;cap[d]=0}for(let p of P){if(p===2||pow(2,L,p)!==1)continue;let d=ds.find(d=>pow(2,d,p)===1);cap[d]++;for(let e of ds)if(e%d===0)while(phi[e]%BigInt(p)===0n)phi[e]/=BigInt(p)}for(let d of ds){let x=phi[d];while(x>=2000001n){cap[d]++;x/=2000001n}}for(let d of seeds)cap[d]--;return cap}
function pc(x){let n=0;while(x){let a=Number(x&0xffffffffn)>>>0;a-=a>>>1&0x55555555;a=(a&0x33333333)+(a>>>2&0x33333333);n+=((a+(a>>>4)&0x0f0f0f0f)*0x01010101)>>>24;x>>=32n}return n}
function audit(L,small){
 let cap=capacity(L),all=(1n<<BigInt(L))-1n;
 function mask(d,r){let x=0n;for(let i=r;i<L;i+=d)x|=1n<<BigInt(i);return x}
 let seed=seeds.map((d,i)=>mask(d,ph[i])),cover=0n,db=0n;
 for(let m of seed){db|=cover&m;cover|=m}
 let H=all^cover,priv=seed.map(m=>m&~db),cs={};
 for(let [ds,c] of Object.entries(cap)){let d=+ds;if(!c)continue;let a=[];for(let r=0;r<d;r++){let m=mask(d,r);if((m&db)||!(m&H)||priv.some(x=>(x&~m)===0n))continue;a.push({d,r,m,h:m&H})}if(a.length)cs[d]={c,a}}
 const rest=Object.keys(cs).map(Number).filter(d=>!small.includes(d));
 let nodes=0,leaves=0,maxgap=-Infinity,allgap=-Infinity,best=[];
 function visit(i,h,cov,dbl,used){
  nodes++;if(i===small.length){leaves++;let vals=[],p=priv.map(x=>x&~dbl);
   for(let d of rest){let mx=0;for(let c of cs[d].a)if(!(c.m&dbl)&&(h&c.h)&&!p.some(x=>(x&~c.m)===0n))mx=Math.max(mx,pc(c.h&h));for(let t=0;t<cs[d].c;t++)vals.push(mx)}
   vals.sort((a,b)=>b-a);let need=pc(h),bounded=vals.slice(0,13-used).reduce((a,b)=>a+b,0)-need,full=vals.reduce((a,b)=>a+b,0)-need;maxgap=Math.max(maxgap,bounded);allgap=Math.max(allgap,full);return
  }
  let d=small[i];visit(i+1,h,cov,dbl,used);
  if(!cs[d])return;if(cs[d].c!==1)throw Error("small cap");
  for(let c of cs[d].a){if(c.m&dbl||!(h&c.h))continue;let dbl2=dbl|(cov&c.m);if(priv.some(x=>(x&~dbl2)===0n))continue;visit(i+1,h&~c.m,cov|c.m,dbl2,used+1)}
 }
 visit(0,H,cover,db,0);return {L,nodes,leaves,maxgap,allgap};
}
console.log(audit(420,[7,10,14,21]),audit(480,[8,10]),audit(540,[9,10,18,27,30]),audit(600,[]),audit(660,[]));
```
JS modular multiplication is exact as products of residues <(2,000,000)^2<2^53; the powers and residual factors use BigInt. The potentially unfactored residues are never presumed prime.

## Archive bridges
- [LRC14 apex opening modes](https://github.com/eliottcassidy2000/math/blob/ac3bcfa6423cd4d18ac6cdcf22d251c075a07882/04-computation/lrc14_apex_opening_modes_s678b.py)
- [Hoffman–Singleton three-edge triangle-hole restriction](https://github.com/eliottcassidy2000/math/blob/ac3bcfa6423cd4d18ac6cdcf22d251c075a07882/05-knowledge/results/lagrange_hoffman_singleton_no_triangle_holes_three_edge_labels_20261212.md)
- [Chebotarev joint ramification/residue degree capacity](https://github.com/eliottcassidy2000/math/blob/ac3bcfa6423cd4d18ac6cdcf22d251c075a07882/research/chebotarev-joint-ramification-residue-degree-capacity.md)
The old apex opening test is a small named-guard compatibility question; Hoffman–Singleton's retained edge labels show obstruction of an otherwise feasible aggregate; the Chebotarev capacity argument counts the joint union before loosening to separate bounds. Here literal cyclic classes, private phases, and bounded order labels yield an exact integer theorem.

## Stronger follow-up (exact full replay)
The printed verifier gives `(period, nodes, leaves, maxgap13, allgap)`:
`(420,115,96,-49,-28), (480,15,9,-23,-1), (540,10555,9263,-4,40), (600,1,1,-23,12), (660,1,1,-70,-37)`.
Thus period480 is also impossible in the second orbit **at any number of guards**, not merely fewer than19: after the 9 legal leaves of orders8/10, even granting every remaining label its independently best compatible phase misses at least one hole. Likewise 420 misses at least28 and 660 at least37 in this stronger audit. This is a strictly stronger conclusion than the simultaneous common 19-guard fence; it independently agrees with Riemann's 9,263-leaf audit at540 and supplies a smaller group certificate at480.
