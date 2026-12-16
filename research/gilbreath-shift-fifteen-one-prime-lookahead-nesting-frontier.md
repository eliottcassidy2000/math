# One prime of look-ahead eliminates the permanent nesting penalty

In the [four frozen cap-109 counterexamples](https://github.com/eliottcassidy2000/math/blob/eb9d27de6254ab2fc02f84802e4ddcd03fcd923f/research/heraclitus_gilbreath_shift15_frozen_reserve_nesting_counterexamples.md), insisting on the sharp one-loss prime cap forces 167 onto a residue that cannot remain optimal at two losses. The conflict persists at **every** later loss budget: pinning that residue costs exactly one additional reserve forever. But **skip 167 initially and spend the very next prime above the one-loss cap on the same site.** Now the first count is unchanged, and all later counts *and caps* are sharp without moving a residue.

| Start prefixes | Minimum one-loss count | Sharp myopic cap | Least one-loss cap allowing all later optima |
|---|---:|---:|---:|
| 105444218…, 180114633…, 276717310… | 103 | 743 | 751 |
| 115744111… | 104 | 751 | 757 |

## Proof

The interval allows only ten reserve primes to double-hit. The only legal double hits at 167 are (1,168) and (2,169) in half-offset coordinates. All four sites already have multiplicity two. At the sharp first cap the ten early primes must cover 18 distinct multiplicity-one sites. The published nine-color assignment covers 17 and the first bank must use 167 on a singleton multiplicity-one site. Thus pinned 167 can never count twice, no matter how much demand increases. On the other hand, with 167 assigned to (1,168) instead, all ten pairs in the published assignment are disjoint and useful from r=2 onward.

Write D_r=Σ_x max(0,r+1−d(x)) for the total new demand at loss budget r. The unrestricted minimum at r≥2 is D_r−10, from the ten double hits and singleton fillers. A prefix pinned at the sharp first cap cannot beat D_r−9; keep every old assignment and append singleton fillers to attain that bound. Singleton contacts already useful at one stage stay useful as demand increases. The later cap in this policy is therefore the prime after the unrestricted optimum's cap.

For the count-optimal look-ahead, substitute the next prime for 167 at the singleton it was to protect. The substitute is greater than 170, so it has no other contact and violates no endpoints. At r=2 put 167 on (1,168) and fill deficits from the smallest unused singleton primes. No other early pair touches 1 or 168, and the first-stage singleton fillers touch only multiplicity-one sites. Thus the new pair is fully useful. The first bank used all primes in its new prefix except 167, which is now filled; every later bank is an initial prime prefix. This attains the exact size and cap at all r≥2, and the next-prime jump is minimal because there is no intermediate prime cap.

The [nestable bases](https://github.com/eliottcassidy2000/math/blob/64c489f019ec7e031c0e8bc0af7ab23332d4e7b5/research/gilbreath-shift-fifteen-nested-optimal-frozen-reserve-prefixes.md) show that a useful future contact can be made early. Here the necessary preparation is instead *not* to consume a flexible prime early. The [CRT-bucket atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/460cc4514b8d8a6e6436a6096c92ce9a8d20eb04/concepts/guarded-computation/crt-bucket-fractional-versus-single-start.md) keeps the prime labels attached to their choices, as the [adaptive cut obstruction](https://github.com/eliottcassidy2000/math/blob/a9cffcb15f71e83913e52ad2b9e06db0eabb34e5/research/petersen-seven-adaptive-distinct-cuts-hamming-obstruction.md) keeps a used query unavailable. These four results are frozen reserve comparisons, not endpoint-primality witnesses.

## Replay through eight losses

```js

const S=["105444218720505187697860336410884988326952133","180114633706432652547716264530048736325885553","276717310961387024036924669692583592489540343","115744111070402560080508270757486291531965543"], H=[0,15,32,54,77,92,125,140,155,170],X=Array.from({length:169},(_,i)=>i+1).filter(x=>!H.includes(x));
const prime=p=>p>=2&&Array.from({length:Math.max(0,Math.floor(Math.sqrt(p))-1)},(_,i)=>i+2).every(d=>p%d);
const A=Array.from({length:107},(_,i)=>i+3).filter(prime), B=[113,127,131,137,139,149,151,157,163,167];
const match=[[163,2,165],[157,5,162],[151,3,154],[149,9,158],[137,6,143],[139,8,147],[131,11,142],[127,14,141],[113,17,130]];
const want=[[103,248,249],[103,249,250],[103,248,249],[104,248,249]];
const legal=(p,x)=>H.every(h=>(h-x)%p!==0);

const all=Array.from({length:16000},(_,j)=>110+j).filter(prime), singles=all.filter(p=>p>170);
const checks=[];
for(const [j,idx] of S.entries()){
 const s=BigInt(idx), d=new Map(X.map(x=>[x,A.filter(p=>(s+2n*BigInt(x))%BigInt(p)===0n).length]));
 const N=want[j][0], demand=(x,r)=>Math.max(0,r+1-d.get(x)), init=match.map(([p,x])=>[p,x]);
 const contacts=(bank,x)=>bank.filter(([p,y])=>(x-y)%p===0).length;
 const v=X.find(x=>d.get(x)===1&&!contacts(init,x)&&legal(167,x));
 const hot=init.concat([[167,v]]), cool=init.slice();
 function fill(bank,r){
   const used=new Set(bank.map(([p])=>p));
   const cnt=new Map(X.map(x=>[x,contacts(bank,x)])); let i=0;
   for(const x of X)while(cnt.get(x)<demand(x,r)){
     while(used.has(singles[i]))i++;
     const p=singles[i++];if(!p||!legal(p,x))throw Error("singleton");
     bank.push([p,x]);cnt.set(x,cnt.get(x)+1);
   }
 }
 fill(hot,1);fill(cool,1);
 const cap=bank=>Math.max(...bank.map(([p])=>p));
 if(hot.length!==N||cool.length!==N||cap(hot)!==all[N-1]||cap(cool)!==all[N])throw Error("opening");
 if(X.filter(x=>X.includes(x+167)&&legal(167,x)).some(x=>(v-x)%167===0)
    ||![1,168].every(x=>d.get(x)===2&&!contacts(cool,x)))throw Error("167");
 cool.push([167,1]);
 for(let r=2;r<=8;r++){
   fill(hot,r);fill(cool,r);
   const C=X.reduce((a,x)=>a+demand(x,r),0)-10;
   if(hot.length!==C+1||cool.length!==C||cap(hot)!==all[C]||cap(cool)!==all[C-1])throw Error([j,r]);
 }
 checks.push([N,all[N-1],all[N]]);
}
if(JSON.stringify(checks)!=="[[103,743,751],[103,743,751],[103,743,751],[104,751,757]]")throw Error("caps");

```
