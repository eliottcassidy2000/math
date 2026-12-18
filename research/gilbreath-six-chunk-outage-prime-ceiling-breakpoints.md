# The exact seven-read ceiling under disclosed shift outages

Extend the [installed outage menu table](https://github.com/eliottcassidy2000/math/blob/9d67e19a58a70d0ed75d866fb254165bee5389ce/research/gilbreath-six-chunk-installed-menu-outage-budgets.md). Keep the original budgets of three flagged shift erasures during play and three hidden global prime losses. Add o disclosed outages before play. This time fix the optimal **seven-read horizon** and minimize the prime ceiling, first without any restriction on the installed menu and then with the exact minimum installed cardinality achievable at unbounded prime ceiling (9,11,13 respectively).

| Disclosed outages | Installed-size restriction | Least ceiling | Previous useful prime | Minimum installed shifts at this ceiling | Menus at that minimum |
|---:|---|---:|---:|---:|---:|
| 1 | unrestricted (16 allowed) | 553,198,523 | 543,704,461 | 15 | 2 |
| 1 | 9 | 4,197,553,769 | 3,904,786,583 | 9 | 1 |
| 2 | unrestricted (16 allowed) | 1,501,899,131 | 1,498,111,651 | 15 | 1 |
| 2 | 11 | 4,197,553,769 | 3,904,786,583 | 11 | 1 |
| 3 | unrestricted (16 allowed) | 2,306,179,223 | 2,306,179,219 | 15 | 1 |
| 3 | 13 | 3,546,978,769 | 3,539,212,013 | 13 | 1 |

The nine-shift one-outage optimum and eleven-shift two-outage optimum both require **4,197,553,769**, the largest useful prime on the whole profile. With thirteen installed shifts and three outages the least ceiling is smaller, 3,546,978,769. That is not a paradox: the outage budget starts higher, but thirteen installed shifts give more possible reads than nine or eleven. The table concerns only the finite 62-word carrier.

## Exact blockers immediately below the full-menu breakpoints

At the previous useful prime in the unrestricted rows, the failing *exactly o*-element outage sets are:
- o=1: the three singletons on {54,68,144}.
- o=2: the three pairs of {54,68,144}.
- o=3: all ten triples of {54,68,120,144,228}.

Thus the failing sets on those particular boundary layers are complete subset families, rather than a scattered list. This follows by enumerating the complement 16−o menus and evaluating the same exact seven-read predicate; it is not a claim about every larger outage set or all other prime ceilings.

Every threshold prime in the table adds a physical flag at exactly one word–shift pair:
```
553198523: 60298638779 at shift 228
4197553769: 46173091259 at shift 200
1501899131: 46558873019 at shift 42
2306179223: 25367971259 at shift 194
3546978769: 60298638779 at shift 294
```
In particular the largest prime occurs only at start 46173091259, shift 200 (the marked integer is 11 times that prime). It is not just an arbitrary far-out supply of prime labels. A simple general consequence: if raising the ceiling changes flags at only shift h, any newly successful menu must contain h, and after removing h it must withstand one fewer pre-play outage at the *old* ceiling. Indeed an adversary may spend an outage on h, after which the two games are identical.

## Replay

Use E,H,P and the lists F[word][shift] of distinct proper factors from the [mixed-fault replay](https://github.com/eliottcassidy2000/math/blob/94862ec75965dc670ee749a422e75518c06f233d/research/gilbreath-six-chunk-simultaneous-shift-and-prime-erasures.md); let labels be the sorted distinct union from F. For a fixed cap the function below decides admissibility at any exact menu size, allowing the strategy to depend on the known outages. Exact o deletions suffice by monotonicity in installed menus. Pre-play resilience is monotone in the prime ceiling, so comparing consecutive useful primes gives the complete lower and upper certificates. With all shifts permitted, the tests use menu size 16, since any smaller winning menu works after installing extra names.
```js
function ready(cap,horizon,e,f) { const Pc=new Uint8Array(65536);Pc.fill(f+1);Pc[0]=0;const pc=new Uint8Array(65536);
 for(let i=1;i<65536;i++)pc[i]=pc[i>>1]+(i&1);
 for(const row of F){
  const P=[...new Set(row.flat().filter(p=>p<=cap))],m=new Map(P.map((x,i)=>[x,1n<<BigInt(i)])),B=row.map(r=>r.reduce((s,p)=>s|(m.get(p)||0n),0n)),U=[0n];
  for(let u=1;u<65536;u++){const v=u&-u,z=U[u^v]|B[31-Math.clz32(v)];U[u]=z;let c=0;for(let x=z;x&&c<Pc[u];x&=x-1n)c++;if(c<Pc[u])Pc[u]=c;}
 }
 const lim=Array.from(Pc);for(let k=0;k<e;k++)for(let u=65535;u>0;u--)for(let w=u;w;w&=w-1)lim[u]=Math.min(lim[u],lim[u^(w&-w)]);
 const me=new Map(),cl=new Map();
 function clean(N,V,b){if(Pc[N]>f)return true;if(!b||Pc[N|V]<=f)return false;const key=[N,V,b].join();if(cl.has(key))return cl.get(key);
  for(let w=V;w;w&=w-1){const a=w&-w;if(clean(N|a,V^a,b-1)){cl.set(key,true);return true;}}cl.set(key,false);return false;}
 function ok(N,V,b,e){if(Pc[N]>f)return true;if(b<=e||pc[V]<e+1||!clean(N,V,Math.min(b,pc[V])-e))return false;if(!e)return true;
 const key=[N,V,b,e].join();if(me.has(key))return me.get(key);
 for(let w=V;w;w&=w-1){const a=w&-w;if(ok(N|a,V^a,b-1,e)&&ok(N,V^a,b-1,e-1)){me.set(key,true);return true;}}
 me.set(key,false);return false;}

 const rm=new Map();function robust(U,o){if(pc[U]<o||lim[U]<=f)return false;if(o===0)return ok(0,U,horizon,e);const k=(U<<3)|o;if(rm.has(k))return rm.get(k);for(let w=U;w;w&=w-1)if(!robust(U^(w&-w),o-1)){rm.set(k,false);return false;}rm.set(k,true);return true;}
 function feasible(o,m,count=false){if(!robust(65535,o))return count?[]:false;if(m===16)return count?[65535]:true;const out=[];for(let u=1;u<65536;u++)if(pc[u]===m&&robust(u,o)){if(!count)return true;out.push(u);}return count?out:false;}
 return feasible;
}
const labels=[...new Set(F.flat(2))].sort((a,b)=>a-b);
for(const [o,m,cap,prev] of [[1,16,553198523,543704461],[1,9,4197553769,3904786583],[2,16,1501899131,1498111651],[2,11,4197553769,3904786583],[3,16,2306179223,2306179219],[3,13,3546978769,3539212013]]) {
 const i=labels.indexOf(cap);
 if(labels[i-1]!==prev || ready(prev,7,3,3)(o,m) ||
    !ready(cap,7,3,3)(o,m))throw Error("threshold");
}
```
For the unrestricted-row minimum installed sizes, traverse m=1,…,16 at the new ceiling. For the boundary blockers call `ready(prev,7,3,3)(0,16-o,true)` and take the complements of all 16−o menus absent from that returned list.

Archive lenses: [transversal triple fault budgets](https://github.com/eliottcassidy2000/math/commit/b08db1ca4e0914a4051365cc69871dad98558b9b) give a contrasting case where a complete family controls local failures; [monotone sliding seams](https://github.com/eliottcassidy2000/math/commit/26b497cc091bff8009c5cad76e12916f52ebe3da) illustrate certifying a threshold by adjacent monotone comparisons; [punctured Latin readers](https://github.com/eliottcassidy2000/math/commit/55fd7111672ef89964cc4dc1a5215e29fe94e0de) distinguish the hidden report state from which probes remain installed. No actual infinite prime wall is proved here.
