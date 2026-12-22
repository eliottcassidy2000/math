# The optimal wheel phase changes when only three guards may vary

[Euclid's unrestricted census](https://github.com/eliottcassidy2000/math/blob/fb5e2e94631e629169edb3f40be837ffca555035/research/euclid-gilbreath-primorial30030-full-crt-fence-optimum.md) found that phase 8999 is uniquely cheapest when each mask chooses all its guards independently (cap 47). Impose the [three-variable-prime constraint](https://github.com/eliottcassidy2000/math/blob/79390330fd73bb462460fbd4fb95a6aae631eda2/research/littlewood-gilbreath-three-variable-guard-sharp-cutoff-59.md) instead. Among all 16 viable phases mod 30030 the optimum is **59**, attained exactly at **11309 and 21011**. At 8999 the cap is now **61**. If the fixed guards must cover the shared background on their own, 11309 is the unique minimizer at 59; 21011 rises to 61.

This is a marked CRT cover for the same 12/18 three-switch gap cube. Phase 11309 already has an [actual verified prime cube](https://github.com/eliottcassidy2000/math/blob/12a803262bb45bd2630b7b0cb4cd7ef0182e2b36/research/erdos-gilbreath-full-actual-three-switch-cube-common-mod30030.md), but that result does not give primality for these new guard vectors. Least holes, cheapest free phasing, and cheapest synchronized phasing are distinct objectives.

| Start phase | Common holes (excluding three switch holes) | Three variable guards, optimal cap | With a separately covered common background |
|---:|---:|---:|---:|
| 991 | 11 | 61 | 61 |
| 3301 | 12 | 61 | 61 |
| 4379 | 10 | 61 | 61 |
| 6689 | 10 | 67 | 67 |
| 8999 | 10 | 61 | 61 |
| 11309 | 9 | 59 | 59 |
| 14389 | 11 | 61 | 67 |
| 16391 | 12 | 61 | 67 |
| 16699 | 10 | 61 | 67 |
| 18701 | 12 | 67 | 67 |
| 19009 | 11 | 61 | 67 |
| 21011 | 11 | 59 | 61 |
| 21319 | 11 | 61 | 67 |
| 23321 | 12 | 61 | 61 |
| 26401 | 12 | 61 | 61 |
| 28711 | 11 | 61 | 61 |

At phase 11309, a witness is shared (p,v) pairs `[[41,2],[29,16],[31,6],[37,8],[43,19],[47,3],[53,44],[59,20]]` and variable pairs by mask order `[[[17,1],[19,10],[23,9]],[[17,12],[19,10],[23,9]],[[17,1],[19,4],[23,9]],[[17,12],[19,4],[23,9]],[[17,1],[19,10],[23,3]],[[17,12],[19,10],[23,3]],[[17,1],[19,4],[23,3]],[[17,12],[19,4],[23,3]]]`, with start residue −v mod p. A witness at 21011 is shared `[[23,4],[31,6],[41,15],[29,5],[43,26],[47,2],[53,20],[59,8]]`, variable `[[[17,1],[19,10],[37,4]],[[17,12],[19,10],[37,4]],[[17,1],[19,4],[37,4]],[[17,8],[19,2],[37,12]],[[17,1],[19,10],[37,35]],[[17,12],[19,10],[37,35]],[[17,1],[19,4],[37,35]],[[17,8],[19,15],[37,12]]]`.

## Exact replay

The three variable primes must be assigned bijectively to the three optional holes. Enumerate the six permutations on each mask, form unions of residual common holes, and prune supersets. On the fixed side enumerate each prime that covers two or more still-uncovered sites, and finish the singleton obligations by bipartite matching. The code computes and checks both sides of every claimed cutoff.

```js
const W=[2,3,5,7,11,13], P=[17,19,23,29,31,37,41,43,47,53,59,61,67];
let H,Q;
const base=[0,30,60,90,102], ends=[[12,18],[42,48],[72,78]], union=base.concat(ends.flat());
const perms=[[0,1,2],[0,2,1],[1,0,2],[1,2,0],[2,0,1],[2,1,0]];
const mask=(p,v)=>H.reduce((m,x,i)=>m|((x%p===v)<<i),0);
const legal=(p,v,K)=>K.every(x=>x%p!==v);
function can(T,F){
 const opts=F.map(p=>[...new Set(H.map(x=>x%p))].filter(v=>legal(p,v,union)).map(v=>mask(p,v)));
 function run(j,S,used){
  if(!S)return true;
  if(j===F.length){
   const assign=new Map();
   function aug(i,seen){
    for(let k=0;k<F.length;k++)if(!(used>>k&1)&&!seen.has(k)&&opts[k].some(m=>m>>i&1)){
     seen.add(k);
     if(!assign.has(k)||aug(assign.get(k),seen)){assign.set(k,i);return true;}
    }
    return false;
   }
   for(let i=0;i<H.length;i++)if((S>>i&1)&&!aug(i,new Set()))return false;
   return true;
  }
  for(let m of opts[j]){let u=S&m;if((u&(u-1))&&run(j+1,S&~m,used|(1<<j)))return true;}
  return run(j+1,S,used);
 }
 return run(0,T,0);
}
function count(cap,separate){
 const ps=P.filter(p=>p<=cap);let result=0;
 for(let i=0;i<ps.length;i++)for(let j=i+1;j<ps.length;j++)for(let k=j+1;k<ps.length;k++){
  const V=[ps[i],ps[j],ps[k]], F=ps.filter(p=>!V.includes(p));let R=[0];
  for(let w=0;w<8&&R.length;w++){
   const K=base.concat(ends.map((a,t)=>a[w>>t&1])), O=ends.map((a,t)=>a[1-(w>>t&1)]);
   const local=perms.map(a=>a.map((t,b)=>[V[b],O[t]%V[b]])).filter(a=>a.every(([p,v])=>legal(p,v,K)))
                    .map(a=>Q&~a.reduce((m,[p,v])=>m|mask(p,v),0));
   const next=[...new Set(R.flatMap(x=>local.map(y=>x|y)))];
   R=next.filter(x=>!next.some(y=>y!==x&&(x&y)===y));
  }
  if(R.some(T=>can(separate?Q:T,F)))result++;
 }
 return result;
}

const table=[[991,11,61,61],[3301,12,61,61],[4379,10,61,61],[6689,10,67,67],[8999,10,61,61],[11309,9,59,59],[14389,11,61,67],[16391,12,61,67],[16699,10,61,67],[18701,12,67,67],[19009,11,61,67],[21011,11,59,61],[21319,11,61,67],[23321,12,61,61],[26401,12,61,61],[28711,11,61,61]];
const phases=Array.from({length:30030},(_,r)=>r).filter(r=>W.every(p=>union.every(x=>(r+x)%p)));
if(phases.join()!==table.map(x=>x[0]).join())throw Error("phases");
for(let [r,h,a,b] of table){
 H=Array.from({length:52},(_,i)=>2*i).filter(x=>!union.includes(x)&&W.every(p=>(r+x)%p));
 Q=(1<<H.length)-1;
 if(H.length!==h||count(a-1,false)||!count(a,false)||count(b-1,true)||!count(b,true))throw Error([r,h,a,b]);
}
```
