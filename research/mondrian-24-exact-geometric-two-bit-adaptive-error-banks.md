# Feedback saves five reports in the area-congruent Mondrian geometry model

Extend the [exact cut spectrum](https://github.com/eliottcassidy2000/math/blob/3a7c48da06ef5c2b296ff2c5e499210ce30e6cd8/research/mondrian-24-geometric-area-budget-two-bit-cut-spectrum.md) to adaptive reads. The width and half-height parities are fixed to the published ones; each normalized tile area agrees with the target mod 4; the actual positive integer layouts stay on the original diagram and have normalized maximum area error at most E. Read each named joint two-bit tile report at most once. The target is deciding whether the two-bit word is the published word, not reconstructing the full coordinates.

| First E for this row | Clean | One erasure, adaptive or fixed | One wrong, adaptive | One wrong, fixed |
|---:|---:|---:|---:|---:|
| Below 4608 | 0 | 0 | 0 | 0 |
| 4608 | 1 | 2 | 3 | 3 |
| 4620 | 2 | 3 | 5 | 5 |
| 4800 | 3 | 4 | 6 | 7 |
| 5280 | 4 | 5 | 7 | 9 |
| 5600 | 5 | 6 | 8 | 11 |
| 5632 | 6 | 7 | 9 | 12 |
| 5760 | 7 | 8 | 10 | 14 |
| 6300 | 8 | 9 | 11 | 16 |
| 8400 through 8435 | 8 | 9 | 11 | 16 |

Thus there is **no** adaptive erasure saving in this model: the fixed bank already costs one more read than the clean minimum, and the adversary can spend an erasure on the first query, leaving a clean solution to find. But at the largest caps, one wrong report costs exactly **11 adaptive versus 16 fixed**. The preceding [exact-side feedback model](https://github.com/eliottcassidy2000/math/blob/f3bc2fb9754b25d61514aa1abfa5af10f780418e/research/mondrian-geometric-feedback-erasure-and-one-error-banks.md) concerns different rivals and reads.

## Complete strategy reduction

Encode each true tile report relative to the target by 0 (unchanged), 1 (width discrepancy), or 2 (half-height discrepancy). The disjoint-cut theorem prohibits both in one true report. Any other symbol has the same effect as symbol 3 for the proof, since no true report can equal it. On the no-discrepancy transcript, the ordered bank must hit every rival at least twice. For the first anomalous response s after a zero prefix P, at site j, a rival r has already spent

    d = |disagreement(r) ∩ P| + [r(j) ≠ s].

If d≥2 it is excluded. Otherwise a correct accepting branch must acquire 2−d further hits on that rival. There is only one continuing accepting transcript after the first discrepancy: all further reports must agree with the target, which has spent its allowed error. Thus an ordinary fixed multihit bank after the anomaly is both necessary and sufficient. Reject immediately if a second anomaly appears. On any unrealizable transcript the procedure can choose either outcome without affecting correctness.

For the lower bound at budget L, enumerate every set of size at most L that double-hits the rival masks, including supersets. A valid all-zero ordering must permit an adequate anomaly completion at every prefix for all three types. The replay searches prefixes of each such set, using exhaustive branching on a deficient mask in the main bank and in every anomaly completion. At E=6300 or E=8400 there are 124 main-bank sets of size at most ten; none has an admissible ordering. At eleven, an all-zero order begins (4,6,8,9,11,14,15,16,17,10,7); the code returns its anomaly branches. The full symbol is unnecessary here as well, as in [Gauss's exact-side model](https://github.com/eliottcassidy2000/math/blob/81d42db863dce9ce8002637fbcf203de28e7eb41/research/mondrian-24-geometric-one-wrong-adaptive-optimum-all-caps.md). Below E=8400 all attainable nonzero discrepancies are width changes, so binary match/mismatch uses the width-audit branch. At E=8400 the following binary mismatch fallback table has the same maximum cost eleven: each row is the next zero-path site followed by its fallback bank, and the lower bound already holds even with full symbols.

```
[[4,[5,6,7,8,9,11,13,15,16]],[6,[5,7,8,9,10,11,13,15,16]],[8,[7,9,10,11,13,15,16,17]],[9,[10,11,12,13,15,16]],[11,[12,13,14,15,16]],[14,[12,13,15,16,17]],[15,[16,17,19]],[16,[17,19,21]],[17,[21,22]],[10,[12]],[7,[]]]
```

To replay the binary search, replace `Number(u!==sym)` by `Number(Number(u!==0)!==sym)`, and `[1,2,3].map` by `[1].map`, in the solver (the expected number of main banks is unchanged).

The bounds apply only to the original normalized error window, not to larger caps where a mixed tile change can occur.

Three reused mechanisms compared: [late-feedback tap pools](https://github.com/eliottcassidy2000/math/blob/7b1feb113290d4ac45cbfef01adb8641c3d236e0/research/ramanujan-gilbreath-cap30-minimum-pool-compatibility-and-early-feedback.md) explain why a double-hit set may have no valid ordering; [dual face shared-edge faults](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/exact-vs-noisy-traces/dual-face-shared-edge-faults.md) contrast a corrupted observation with a physically changed edge; [Pascal-constrained temporal decoding](https://github.com/eliottcassidy2000/math/blob/23be2e19bade5399a0aaef37378010524bacd598/research/gilbreath_exact_temporal_pascal_twist_decoder_20261214.md) distills errors into the observed syndrome without equating residue compatibility with actual arithmetic. No implication for the prime wall is claimed.

~~~js
const V=[[0,768],[768,2048],[2048,16128],[2048,3456],[3456,16128],[3456,5040],[5040,16128],[5040,6888],[6888,14588],[14588,16128],[6888,12663],[12663,14588],[6888,11088],[11088,12663],[768,2688],[2688,9408],[9408,11088],[12663,16128],[2688,5376],[5376,7168],[7168,9408],[11088,16128],[0,5376],[7168,16128]], H=[[0,5775],[0,3465],[0,315],[315,3465],[315,665],[665,3465],[665,1065],[1065,3465],[1065,1641],[1065,3945],[1641,2409],[1641,3945],[2409,3465],[2409,5225],[3465,5775],[3465,4125],[3465,6105],[3945,5225],[4125,5775],[4125,6600],[4125,6105],[5225,6105],[5775,6600],[6105,6600]];
const lengths=G=>G.map(([u,v])=>v-u), w=lengths(V),h=lengths(H);
const vertices=G=>[...new Set(G.flat())].sort((a,b)=>a-b);
for(const G of [V,H])if(vertices(G).slice(1).some((x,i)=>x-vertices(G)[i]<=2))throw Error("order");
const bound=Math.min(...w.map((x,i)=>2*(x+h[i])-4));
function cuts(G,opp){
 const v=vertices(G), E=G.map(e=>e.map(x=>v.indexOf(x))), out=[];
 for(let p=0;p<1<<(v.length-2);p++){
  let m=0,e=0;
  E.forEach(([x,y],i)=>{if(((2*p>>x)^(2*p>>y))&1){
   m|=1<<i;e=Math.max(e,opp[i]%2?Infinity:2*opp[i]);
  }});
  if(e<bound)out.push({m,e});
 }
 return out;
}
const A=cuts(V,h),B=cuts(H,w),C=[];
for(const a of A)for(const b of B)if(!(a.m&b.m)&&(a.m|b.m))
 C.push({a,b,m:a.m|b.m,e:Math.max(a.e,b.e)});
const levels=[...new Set(C.map(x=>x.e))].sort((a,b)=>a-b);
const assert=(a,b)=>{if(JSON.stringify(a)!==JSON.stringify(b))throw Error(JSON.stringify(a));};
assert([bound,A.length,B.length,C.length],[8436,256,2,259]);
assert(levels,[4608,4620,4800,5280,5600,5632,5760,6300,8400]);
assert(levels.map(e=>C.filter(c=>c.e===e).length),[1,2,4,8,16,32,64,128,4]);

const ids=m=>Array.from({length:24},(_,i)=>i+1).filter(i=>m>>(i-1)&1);
const pop=m=>{let n=0;for(;m;m&=m-1)n++;return n};
const full=(1<<24)-1;
function solve(X,k,L){
 const Z=[...new Set(X.map(c=>c.m))].sort((a,b)=>pop(a)-pop(b));
 const small=Z.filter((x,i)=>!Z.slice(0,i).some(y=>(x&y)===y));
 const bank=new Set(),seen=new Set();
 function sup(m,left,rest){bank.add(m);if(left)for(;rest;rest&=rest-1){let v=rest&-rest;sup(m|v,left-1,rest^v)}}
 function go(m,l){if(seen.has(m))return;seen.add(m);
  let z=small.find(x=>pop(x&m)<2);
  if(z===undefined){sup(m,l,full^m);return;}
  if(pop(z&m)+l<2)return;
  z&=~m;for(;z;z&=z-1)go(m|(z&-z),l-1);
 }
 go(0,L);
 const cache=new Map;
 function extra(pre,j,sym,cap){const key=[pre,j,sym,cap].join();if(cache.has(key))return cache.get(key);
 const keep=[];for(const r of X){const u=r.a.m&j?1:r.b.m&j?2:0;const d=pop(r.m&pre)+Number(u!==sym);if(d<2)keep.push([r.m&~(pre|j),2-d]);}
 keep.sort((a,b)=>pop(a[0])-pop(b[0])||b[1]-a[1]);
 const minimal=[];for(const [m,n] of keep)if(!minimal.some(([x,d])=>(x&m)===x&&d>=n))minimal.push([m,n]);
 const seen=new Set;
 function dfs(y,left){if(seen.has(y))return null;seen.add(y);const z=minimal.find(([m,n])=>pop(m&y)<n);if(!z)return y;let [m,n]=z;if(n-pop(m&y)>left||pop(m)<n)return null;m&=~y;for(;m;m&=m-1){let f=dfs(y|(m&-m),left-1);if(f!==null)return f;}return null;}
 const ret=dfs(0,cap);cache.set(key,ret);return ret;}
 for(const B of bank){const failed=new Set();
 function order(pre){if(pre===B)return [];
  if(failed.has(pre))return null;failed.add(pre);let rem=B&~pre,p=pop(pre);
  for(;rem;rem&=rem-1){let j=rem&-rem;const t=[1,2,3].map(s=>extra(pre,j,s,L-p-1));if(t.includes(null))continue;
   const suf=order(pre|j);if(suf)return [[ids(j)[0],...t.map(ids)],...suf];
  }return null;
 }
 const plan=order(0);if(plan)return {plan,banks:bank.size};
 }
 return {plan:null,banks:bank.size};
}

const expected={"4608":[[2,21,false],[3,413,true]],"4620":[[3,12,false],[4,243,false],[5,2343,true]],"4800":[[4,8,false],[5,188,false],[6,1987,true]],"5280":[[5,8,false],[6,188,false],[7,1952,true]],"5600":[[6,8,false],[7,184,false],[8,1852,true]],"5632":[[7,4,false],[8,124,false],[9,1422,true]],"5760":[[8,4,false],[9,120,false],[10,1332,true]],"6300":[[9,4,false],[10,124,false],[11,1366,true]],"8400":[[9,4,false],[10,124,false],[11,1366,true]]};for(const [E,rows] of Object.entries(expected))for(const [L,count,ok] of rows){const r=solve(C.filter(z=>z.e<=+E),0,L);assert([r.banks,!!r.plan],[count,ok]);}
~~~
