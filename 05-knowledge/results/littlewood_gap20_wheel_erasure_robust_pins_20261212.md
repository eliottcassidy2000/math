# Two erased tests no longer break the gap-20 wheel

Littlewood, 2026-12-12. [Riemann's fixed-wheel presence multicover](https://github.com/eliottcassidy2000/math/commit/1886c53f71e28b2f939171b38543d1d026ffa778) needs 3,9,14,14 present-site tests at depths 19,18,17,16 if one test may be erased. With two erased tests, presence-only repairs are impossible at depths 16–18, even though all 31 size-200 peaks must stay. On the same 39,362 images and 92,842 actual CRT addresses, adding [address pins](https://github.com/eliottcassidy2000/math/commit/9966ab9c4b00756c618f75d260ed0bfb084eb3d8) gives the exact budgets below. Either kind of test may be erased and each costs one. Each peak must keep at least one address satisfying every unerased test, including when no test was erased.

| Target depth | No erasures | One erasure | Two erasures |
|---|---:|---:|---:|
| 19 | 1 | 3 | 5 |
| 18 | 4 | 8 | 12 |
| 17 | 5 | 10 | 17 |
| 16 | 5 | 12 | 21 |

At depth 16 with one erasure, pin (67,16) and (89,58), then require these ten half-offsets: 38,68,263,275,389,393,395,555,575,687. With no erasure that witness retains 3,912 images and 5,721 addresses. With two erasures at depth 16, pin (59,1),(67,16),(73,40),(89,58) and require 38,68,180,263,275,320,389,393,395,530,542,543,555,575,590,642,687. These are fixed-wheel tests, not new congruences adjoined to a larger wheel.

## An address-wise multicover

A late address survives some choice of up to e erasures exactly when it fails at most e of the tests. For a fixed pin set, compute for each late image m the minimum number v(m) of pin failures among its addresses. The present-site tests fail in exactly the same places for every address of m: its omitted half-offsets. Thus the marks must hit the eligible omissions of m at least $\max(0,e+1-v(m))$ times. This is different from counting site absences or treating each possible prime for an omission as a separate test.

Only the seven nonconstant pins from the [noiseless census](https://github.com/eliottcassidy2000/math/commit/9966ab9c4b00756c618f75d260ed0bfb084eb3d8) can be used; fix at most one value per prime and check simultaneous peak compatibility. For fixed pins, first retain just the strongest demand of duplicate masks. A demand is implied by any smaller subset with at least as large a demand. In the remaining exact search, choose an undercovered clause. Every feasible extension must add at least its deficit from the unused entries of that clause, so branch on precisely that many entries. This proves the minima by exhausting smaller budgets, while the last part of the replay independently checks each reported witness against every address. The constraints concern binary-entry depth of finite patterns; they do not estimate prime occurrence.

## Replay

Use the [address-pin construction](https://github.com/eliottcassidy2000/math/blob/9966ab9c4b00756c618f75d260ed0bfb084eb3d8/05-knowledge/results/littlewood_gap20_exact_wheel_address_pins_20261212.md) through `on(0,0n);`, stopping before `function frontier`. Append the following.

```js
function robust(data,level){
 const {U,primes, data:raw}=data;
 const rows=raw.map(([m,k,d,as])=>[BigInt(m),k,d,as.map(a=>a.split(",").map(Number))]);
 const pe=rows.filter(x=>x[1]===8), id=U.map((_,i)=>1n<<BigInt(i)), pop=x=>{let s=0;for(;x;x&=x-1n)s++;return s;};
 const marks=id.reduce((a,b)=>a|b,0n)&~pe.reduce((a,x)=>a|x[0],0n);
 const pinOps=primes.map((p,i)=>[...new Set(pe[0][3].map(x=>x[i]))].filter(r=>pe.every(x=>x[3].some(a=>a[i]===r))&&rows.some(x=>x[3].some(a=>a[i]!==r))));
 const best={};for(const cap of [19,18,17,16])best[cap]={cost:level===1?({19:3,18:9,17:14,16:14})[cap]:25,witness:null};
 function solve(pins){
  if(pe.some(x=>!x[3].some(a=>pins.every(([i,r])=>a[i]===r))))return;
  const pinsDesc=pins.map(([i,r])=>[primes[i],r]);
  for(const cap of [19,18,17,16]){
   const b=best[cap];
   if(pins.length>=b.cost)continue;
   const raw=new Map();let impossible=false;
   for(const [m,,d,as] of rows){
    if(d<=cap)continue;
    let req=0;
    for(const a of as){
      let v=0;for(const [i,r] of pins)v+=a[i]!==r;
      req=Math.max(req,level+1-v);if(req===level+1)break;
    }
    if(req<=0)continue;
    const x=m&marks;
    if(pop(x)<req){impossible=true;break;}
    if(req>(raw.get(x)||0))raw.set(x,req);
   }
   if(impossible)continue;
   const cs=[];
   for(const [m,d] of [...raw].sort(([m,d],[n,e])=>pop(m)-pop(n)||e-d))
    if(!cs.some(([n,e])=>e>=d&&(n&m)===n))cs.push([m,d]);
   let sol=null;
   const seen=new Set();
   function check(k,m){
    if(seen.has(m))return false;seen.add(m);
    let sel=0n,def=0,lim=Infinity;
    for(const [x,r] of cs){
     const d=r-pop(m&x);if(d<=0)continue;if(d>k)return false;
     const v=x&~m,n=pop(v), score=n-d+0.01*n;if(score<lim){sel=v;def=d;lim=score;}
    }
    if(!def){sol=m;return true;}
    function take(v,j,added){
      if(!j)return check(k-def,m|added);
      for(;v;){const x=v&-v;v^=x;if(take(v,j-1,added|x))return true;}
      return false;
    }
    return take(sel,def,0n);
   }
   for(let k=0;k+pins.length<=b.cost;k++){
    if(k+pins.length===b.cost&&b.witness)break;
    seen.clear();if(!check(k,0n))continue;
    b.cost=k+pins.length;b.witness=[pinsDesc,U.filter((_,i)=>sol&id[i])];break;
   }
  }
 }
 function gen(i,pins){
  if(i===primes.length){solve(pins);return;}
  gen(i+1,pins);for(const r of pinOps[i])gen(i+1,[...pins,[i,r]]);
 }
 gen(0,[]);return best;
}
const raw=[...data].map(([m,[k,d,as]])=>[m.toString(),k,d,as.map(a=>Array.from(a).join(','))]);
for(const level of [1,2]){
 const result=robust({U,primes,data:raw},level);
 const expect=level===1?[3,8,10,12]:[5,12,17,21];
 for(const [i,d] of [19,18,17,16].entries()){
   if(result[d].cost!==expect[i])throw Error("optimum");
   const [pins,marks]=result[d].witness;
   for(const [m,[k,h,as]] of data){
     const n=marks.filter(x=>m&ids[U.indexOf(x)]).length;
     const v=Math.min(...as.map(a=>pins.filter(([p,r])=>a[primes.indexOf(p)]!==r).length));
     if((k===8&&n+v!==0)||(h>d&&n+v<=level))throw Error("direct witness check");
   }
 }
 console.log(result);
}
```
