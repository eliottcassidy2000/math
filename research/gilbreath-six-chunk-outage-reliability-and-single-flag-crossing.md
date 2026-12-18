# Exact seven-read reliability and a crossing between single-prime upgrades

The [minimum outage blockers](https://github.com/eliottcassidy2000/math/blob/3b0641d8ec81871b9dcb96617c6eec145a9f975b/research/gilbreath-six-chunk-minimal-outage-blocker-hypergraph.md) are an antichain. For reliability under random outage, the right coefficients count **all** winning sets at each size. Continue the finite seven-read game: three adversarial in-play shift erasures, three hidden global prime losses, all sixteen shifts installed. Independently lose each shift before play with probability p and reveal the resulting unavailable set. If w_d is the number of size-d outage sets on which a seven-read policy still exists, the exact reliability is
```
R(p)=Σ_d w_d p^d(1−p)^(16−d).
```
Only the pre-play outage is randomized; the two internal fault budgets remain worst-case. This is a physical-reader probability, not a distribution of prime gaps.

| Prime ceiling | w_0,w_1,... (remaining coefficients zero) |
|---:|---|
| 179,902,501 | 1, 6, 7, 2 |
| 543,704,461 | 1, 13, 66, 134, 111, 37, 4 |
| 553,198,523 | 1, 16, 76, 154, 137, 52, 5 |
| 1,498,111,651 | 1, 16, 117, 484, 937, 744, 188, 8 |
| 1,501,899,131 | 1, 16, 120, 499, 980, 802, 211, 10 |
| 4,197,553,769 | 1, 16, 120, 560, 1784, 3568, 3260, 1019, 58 |

## The two single-flag upgrades change order once

At 553198523 the new prime produces one new flag, at shift 228. Its improvement relative to the preceding useful prime has exact size coefficients
```
(0,3,10,20,26,15,1).
```
At 1501899131 the new prime produces one new flag, at shift 42. Its improvement relative to the preceding useful prime has coefficients
```
(0,0,3,15,43,58,23,2).
```
Thus the upgrades rescue 75 and 144 sets in total, respectively, but the larger total does not determine the larger small-outage improvement. Set q=p/(1−p). After dividing their difference (first minus second) by the positive factor p(1−p)^15 on 0<p<1, it is
```
3+7q+5q²−17q³−43q⁴−22q⁵−2q⁶.
```
Exactly one sign change and opposite signs at zero and infinity give one crossover; exact rational substitution brackets it by .35897 and .35899. The first upgrade matters more below this outage probability, the second above. The upgrades compare different baselines, not alternative labels at the same ceiling.

More generally, let I_h(p) be the probability over the other 15 shifts that including h changes the result. A single new prime flag at h does not change play when h is absent. Every rescued outage set gives one new pivotal configuration for h, and no other changes of its pivotal status are possible. Hence the improvement in R(p) is exactly (1−p) times the increase in I_h(p). For any one ceiling, the sum of all size-d pivotal counts is (16−d)w_d−(d+1)w_(d+1), by counting the boundary edges between adjacent Boolean layers. These identities track actual outage sets, not just minimum blocker sizes.

## Replay

Take F,H from the [mixed-fault replay](https://github.com/eliottcassidy2000/math/blob/94862ec75965dc670ee749a422e75518c06f233d/research/gilbreath-six-chunk-simultaneous-shift-and-prime-erasures.md). The decision predicate below reuses the same dynamic program. The winning menus are upward closed, so starting at the full menu and descending only from winners visits every possible winner. Each visited menu contributes once.
```js
function ready(cap,horizon,e,f) { const Pc=new Uint8Array(65536);Pc.fill(f+1);Pc[0]=0;const pc=new Uint8Array(65536);
 for(let i=1;i<65536;i++)pc[i]=pc[i>>1]+(i&1);
 for(const row of F){
  const P=[...new Set(row.flat().filter(p=>p<=cap))],m=new Map(P.map((x,i)=>[x,1n<<BigInt(i)])),B=row.map(r=>r.reduce((s,p)=>s|(m.get(p)||0n),0n)),U=[0n];
  for(let u=1;u<65536;u++){const v=u&-u,z=U[u^v]|B[31-Math.clz32(v)];U[u]=z;let c=0;for(let x=z;x&&c<Pc[u];x&=x-1n)c++;if(c<Pc[u])Pc[u]=c;}
 }
 const lim=Array.from(Pc);for(let k=0;k<e;k++)for(let u=65535;u>0;u--)for(let w=u;w;w&=w-1)lim[u]=Math.min(lim[u],lim[u^(w&-w)]);
 const me=new Map(),cl=new Map();
 function clean(N,V,b){if(Pc[N]>f)return true;if(!b||Pc[N|V]<=f)return false;const key=N+65536*V+4294967296*b;if(cl.has(key))return cl.get(key);
  for(let w=V;w;w&=w-1){const a=w&-w;if(clean(N|a,V^a,b-1)){cl.set(key,true);return true;}}cl.set(key,false);return false;}
 function ok(N,V,b,e){if(Pc[N]>f)return true;if(b<=e||pc[V]<e+1||!clean(N,V,Math.min(b,pc[V])-e))return false;if(!e)return true;
 const key=N+65536*V+4294967296*b+68719476736*e;if(me.has(key))return me.get(key);
 for(let w=V;w;w&=w-1){const a=w&-w;if(ok(N|a,V^a,b-1,e)&&ok(N,V^a,b-1,e-1)){me.set(key,true);return true;}}
 me.set(key,false);return false;}

 const rm=new Map();function robust(U,o){if(pc[U]<o||lim[U]<=f)return false;if(o===0)return ok(0,U,horizon,e);const k=(U<<3)|o;if(rm.has(k))return rm.get(k);for(let w=U;w;w&=w-1)if(!robust(U^(w&-w),o-1)){rm.set(k,false);return false;}rm.set(k,true);return true;}
 function feasible(o,m,count=false){if(!robust(65535,o))return count?[]:false;if(m===16)return count?[65535]:true;const out=[];for(let u=1;u<65536;u++)if(pc[u]===m&&robust(u,o)){if(!count)return true;out.push(u);}return count?out:false;}
 return U=>lim[U]>f&&ok(0,U,horizon,e);
}
const want=[[179902501,[1,6,7,2]],[543704461,[1,13,66,134,111,37,4]],[553198523,[1,16,76,154,137,52,5]],[1498111651,[1,16,117,484,937,744,188,8]],[1501899131,[1,16,120,499,980,802,211,10]],[4197553769,[1,16,120,560,1784,3568,3260,1019,58]]];
for(const [c,w] of want){
 const ok=ready(c,7,3,3),seen=new Uint8Array(65536),h=Array(17).fill(0);
 function go(u,d){
  if(seen[u])return;seen[u]=1;
  if(!ok(u))return;
  h[d]++;for(let a=u;a;a&=a-1)go(u^(a&-a),d+1);
 }
 go(65535,0);while(h.length&&!h.at(-1))h.pop();
 if(JSON.stringify(h)!==JSON.stringify(w))throw Error("reliability census");
}
```
Three archive parallels: [reliability of paired Pascal groups](https://github.com/eliottcassidy2000/math/commit/5c5c6d2f7e930c8dbd1016dd1f733fdde9e9f1e6) tracks the full distribution rather than a single fault threshold; [tournament Shapley games](https://github.com/eliottcassidy2000/math/commit/95716c461268250532b77d445255fd98ac6c785b) allocate marginal effects across named coalitions; [Rule 30 extreme influence](https://github.com/eliottcassidy2000/math/commit/295a9e8a0ea984687078746ee04bc2be9ff52b7b) gives a separate warning against assuming independent outcomes of locally distinct reads.
