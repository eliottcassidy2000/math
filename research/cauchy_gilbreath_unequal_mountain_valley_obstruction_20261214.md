# Unit-floor cold mountains cannot form a valley

**Exact structural obstruction for any number of complete mountains.** Consider positive full gaps twice a half-gap word made of unit-floor mountains: start at 1, rise in steps of 1 to a peak h, and descend by 1 to 1, with the valley between neighboring mountains counted once. One may stop during the last ascent. The relevant offsets are successive sums of full gaps, and wheel admissibility means these offsets omit some residue modulo every prime. None of the results here asserts occurrence among actual consecutive primes.

If consecutive peaks have heights b,c,d with **b>c<d** and c≥2, the offsets are not admissible. For complete mountains with all heights at least 5, the entire peak list must be **strictly rising and then strictly falling, except that its maximum may occur twice**. For a truncated final ascent, absence of valleys still holds, and the list strictly rises until its maximum, then weakly falls (with at most two consecutive equal peaks).

## Opposite centers and the local exclusion

Translate the first of these three ascents to start at offset 0. On the first descent the offsets include 2b²−n(n−1) for 1≤n≤b. On the third ascent they include 2b²+2c²−4+n(n+1) for 0≤n≤d. Multiplication by 4 turns these into
```
  8b²+1            − (2n−1)²,
  8b²+8c²−17       + (2n+1)².
```
The center difference is 2(4c²−9). Choose a prime p≡3 mod 4 dividing the member of {2c−3,2c+3} that is 3 modulo 4. Such a prime always exists for c≥2. At p the two charts have the same center and opposite signs. The following sharper forbidden region follows just from the lengths of the finite charts:
```
b ≥ (p+1)/2  and  d ≥ (p−1)/2.
```
In the excluded strict valley one has p≤2c+3 and b,d≥c+1. The third ascent therefore sees **every** quadratic-residue value, including zero. The first descent sees at least every **nonzero** square: its odd arguments start at 1 and cover an entire set of square classes until only zero could still be missing. Their signs are opposed at an inert prime, so their union contains the whole wheel. This reasoning does not use a hot append, Hasse estimates, or saturation on both arms.

In particular, if b,d≥c/2+2 and the selected 2c±3 factor is composite, the sharper exclusion already applies: its smallest inert factor is at most (2c+3)/3. Nearly equal peaks must therefore pay for a prime middle factor or break the local length condition. The exact condition above is preferable when close to an endpoint.

For a flat-bottomed valley, consider the last two equal minima before the next rise. They supply the first four ramps of the [five equal-ramp obstruction](https://github.com/eliottcassidy2000/math/blob/ab8d06eb971094fe0fd04c2fb43be72107046dbd/research/gilbreath_double_quadratic_mountain_pell_cold_delay_20261214.md), and the next ascent contains its fifth ramp. Thus no flat-bottomed valley is allowed either. The same argument forbids a tie on the rising side below the maximum, and any triple tie. Reverse a complete list of mountains to get the corresponding strictness on the falling side. Reversal translates and negates the offsets, preserving admissibility. The assertion does not extend to unequal *floors*: the offset 4 changes, and the forced inert factor need not persist.

## Exact five-ramp example and bounds

Search the unit-floor family consisting of two completed mountains with peaks b,c, then an ascent to d and an optional hot append of half-gap d±4. Require b,c,d≥5, and allow the cap to include the append. The first admissible **cold** five-ramp word has cap **296**. There are four first peak triples: (34,148,5), (34,148,6), (104,148,5), (104,148,6). At the same cap the two with final peak 6 still pass if the last full gap is **20**. For (104,148,6) that gives **505 exact step-two comparisons** before the hot one, 508 labels and span 65,498. Thus the four-ramp cutoff for equal peaks does not survive permitting distinct peaks. It does not improve the four-ramp asymptotic cold-delay coefficient; the fifth ascent here is short.

If one demands the **downward** hot append (last half-gap d−4), the first cap in this family is **548**. The first triples are (83,274,5), (116,274,5), (122,274,5), (188,274,5), (199,274,5). At heights through 420, the one-sided inert-factor filter and actual wheels through 31 leave 128 cold candidates; 72 pass every wheel. The final exact check enumerates offsets, not just signed centers, and only needs primes up to the number of distinct labels. Equal-chart collisions remain a necessary exclusion even when the hot append changes. The arithmetic difficulty of realizing a word on the prime tape remains separate; compare the [actual-prime cold-delay tail](https://github.com/eliottcassidy2000/abstract-structures/blob/f3d9db951bec017b2f49c8e76e172a74c0f61db0/abstract-concepts/gilbreath-cold-step-two-consecutive-prime-sieve-tail.md).

## Three archive draws and what transfers

- [March Worpitzky depth audit](https://github.com/eliottcassidy2000/math/commit/a3a355049ccb8934316df7a60ca10ac6ddb655d9) separated what path reversal actually proves (coefficient duality) from conjectural unimodality. Here reversal transports a proved one-sided no-valley law, without making any statement about tournament polynomials.
- [September inert overlap envelope](https://github.com/eliottcassidy2000/math/blob/b5d08c82b8b22feb375dfc3ba598ceeab638e4c8/05-knowledge/results/creative_20260906_inert_pareto.md) uses opposite marked interval teeth before taking a union. Here the two teeth are full or truncated quadratic images and the overlap identifies their centers. No density estimate transfers from that circle setting.
- [October linear partition staircases](https://github.com/eliottcassidy2000/math/blob/f33a448594ecd6d27213b801314f6fe8227e54b3/05-knowledge/results/graceful_linear_partition_routes_20261019/LINEAR_PARTITION_DIAMETER.md) uses an ordered tight suffix rather than treating all routes with one global scalar. The analogous useful move here was keeping the finite span of each arm: the last missing square on a truncated descent is zero, which the other arm already supplies. The matroid diameter theorem is not used.

## Replay (Node.js)

```js
const H=420, P=[];for(let p=2;p<=5*H+3;p++)if(!P.some(q=>q*q<=p&&p%q===0))P.push(p);
const mod=(x,p)=>(x%p+p)%p;
function offsets(b,c,d,hot){
 const gaps=[];for(const h of [b,c]){for(let i=1;i<=h;i++)gaps.push(2*i);for(let i=h-1;i>=2;i--)gaps.push(2*i);}
 for(let i=1;i<=d;i++)gaps.push(2*i);if(hot)gaps.push(2*d-8);
 const out=[0];for(const g of gaps)out.push(out.at(-1)+g);return out;
}
const Q=P.filter(p=>2<p&&p<32).map(p=>{
 const K=(2**p)-1, V=[];
 for(let h=5;h<=H;h++){
  let A=0,B=0;for(let i=0;i<=Math.min(h,p-1);i++)A|=1<<mod(i*(i+1),p);
  B=A;for(let i=1;i<=Math.min(h,p);i++)B|=1<<mod(2*h*h-i*(i-1),p);V[h]=[A,B,mod(2*(h*h-1),p)];
 }
 return [p,K,V];
});
const shift=(x,k,p,K)=>((x<<k)|(x>>>(p-k)))&K;
let tentative=0,maxBlock=0,hist={},best=[],bestCold=[],cold=0,win=Infinity,cwin=Infinity;
for(let c=5;c<=H;c++){
 const p=P.find(p=>p%4===3&&(2*c+(c%2?-3:3))%p===0);
 for(let b=5;b<=H;b++){
  const dmax=b>=(p+1)/2?Math.min(H,(p-3)/2):H;
  if(dmax<5)continue;
  const F=[];
  for(const [q,K,V] of Q){
   const [_,bp,L]=V[b],[,cp,M]=V[c], U=bp|shift(cp,L,q,K);
   if(U===K)break;
   F.push([q,K,V,U,(L+M)%q]);
  }
  if(F.length!==Q.length)continue;
  for(let d=5;d<=dmax;d++){
   if(F.some(([q,K,V,U,L])=>(U|shift(V[d][0],L,q,K))===K))continue;
   tentative++;
   const w=offsets(b,c,d,false);
   const bad=P.find(p=>p<=w.length&&new Set(w.map(x=>x%p)).size===p);
   if(bad){maxBlock=Math.max(maxBlock,bad);hist[bad]=(hist[bad]??0)+1;continue;}
   cold++;
   const h=Math.max(b,c,d);
   if(h<cwin){cwin=h;bestCold=[];}if(h===cwin)bestCold.push([b,c,d]);
   const z=offsets(b,c,d,true);
   if(P.some(p=>p<=z.length&&new Set(z.map(x=>x%p)).size===p))continue;
   if(h<win){win=h;best=[];}if(h===win)best.push([b,c,d,z.length,z.at(-1)]);
  }
 }
}
const either=bestCold.filter(([b,c,d])=>{
  const w=offsets(b,c,d,false),max=2*Math.max(b,c,d);
  return [2*d-8,2*d+8].some(g=>g>0&&g<=max&&P.every(p=>p>w.length+1||new Set([...w,w.at(-1)+g].map(x=>x%p)).size<p));
});
const same=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
if(!same([tentative,cold,cwin,win],[128,72,148,274])
 || !same(bestCold,[[34,148,5],[34,148,6],[104,148,5],[104,148,6]])
 || !same(either,[[34,148,6],[104,148,6]])
 || !same(best.map(x=>x.slice(0,3)),[[83,274,5],[116,274,5],[122,274,5],[188,274,5],[199,274,5]]))
 throw Error("cold-ramp certificate");
```
