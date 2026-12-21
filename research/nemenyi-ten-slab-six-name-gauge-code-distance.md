# A single name swap gives the closest six-name cubic gauges

Use the [six-name classification by a 2-factor and pentagon](lagrange-ten-slab-six-name-cubic-gauge-classification.md). A read here is the actual gauge sign at a named five-subset of the ten coordinates, not a physical edge or a tournament triangle. The word has 252 positions. The sign itself may be part of the hidden data. The candidates are the six-name gauges only (one may additionally allow the ten ordinary coordinate gauges), not all cubic gauges of arbitrary support.

**Result.** The minimum distance of the signed six-name bank is **24**. If the support is given, it rises to **32**. Therefore the full set of named sign reads recovers the unknown support, gauge, and sign whenever 2e+s≤23 (and not always at 24). A known support gives the larger bound 2e+s≤31. Adding the ordinary coordinate gauges does not change the distance-24 threshold: their mutual distances are 112 or 140, and their distances from any cubic word are 126 by the cubic orthogonality conditions.

## Distance by intersection of supports

We orient the words by the positive infeasible pole in the classification. For distinct supports, fix a labeled pair with a given intersection size t; S₁₀ reduces any other pair with the same t to this pair. The same-support row compares unordered distinct positive-pole words. Counts compare one specified support pair, not all pairs of supports.

| Shared names | Min distance (count) | Max distance (count) |
|---:|---:|---:|
| 2 | 120 (254,016) | 144 (112,896) |
| 3 | 72 (36) | 168 (432) |
| 4 | 56 (48) | 184 (384) |
| 5 | 24 (60) | 220 (60) |
| 6 | 32 (5,400) | 216 (1,800) |

Reversing the sign of one word replaces a distance d by 252−d, and two opposite orientations of the same projective word are distance 252. Thus the extremes give exactly the declared minima; in particular opposite signs are not responsible for the 24.

In the t=5 row all 60 closest pairs agree on their 2-factor and pentagon after transporting the replaced name to the new name. All use the **C₂ stabilizer orbit** from the classification. A single replaced coordinate can therefore be the weakest part of recovery even though all six support names are essential. At t=6 a direct calculation checks the minimum: the positive-pole distance is 8 times the symmetric difference of 2-factor edges plus 12 times the symmetric difference of pentagon edges. Each first factor difference has 4 feasible lifts on each of two reflected weight layers; each pentagon difference has two reflected patterns with six lifts each. Distinct cycles/factors differ in at least four edges. Some distinct 2-factors differ in exactly four, giving 32. The upper bound 216 follows from at most 12 changed 2-factor edges and 10 changed pentagon edges.

## Exact replay on the literal slab positions

Generate the two factors independently. Both words are expanded onto the *same* indexed list of 252 five-subsets. The distance census uses four 840-by-840 rectangles plus the same-support triangle. The packed replay does not quotient positions or relabel individual words before comparing them.

~~~js
const pc=x=>{x=x-((x>>>1)&0x55555555);x=(x&0x33333333)+((x>>>2)&0x33333333);return (((x+(x>>>4))&0x0f0f0f0f)*0x01010101)>>>24};
const small=Array.from({length:64},(_,i)=>i);
const pairs=small.filter(i=>pc(i)===2);
const G=[];for(let i=0;i<1<<15;i++){
 if(pc(i)!==6)continue;
 if(Array.from({length:6},(_,j)=>pairs.filter((p,k)=>(i>>k&1)&&(p>>j&1)).length).every(d=>d===2))
  G.push(new Set(pairs.filter((_,k)=>i>>k&1)));
}
const hp=pairs.filter(p=>!(p&1));const pentagons=[];
for(let i=0;i<1<<10;i++)if(pc(i)===5&&[1,2,3,4,5].every(j=>hp.filter((p,k)=>(i>>k&1)&&(p>>j&1)).length===2))
 pentagons.push(new Set(hp.filter((_,k)=>i>>k&1)));
if(G.length!==70||pentagons.length!==12)throw Error('factors');
const slab=Array.from({length:1024},(_,i)=>i).filter(i=>pc(i)===5);
function lab(S){
 const P=slab.map(u=>S.reduce((s,j,i)=>s|((u>>j&1)<<i),0));
 const out=[];
 for(const g of G)for(const h of pentagons){
  const a=new Uint32Array(8),value=x=>{
   let k=pc(x);
   if(k<3)return 1^value(63^x);
   if(k===5)return 1;
   if(k===4)return +g.has(63^x);
   return x&1?+h.has(x^1):1^+h.has(62^x);
  };
  for(let i=0;i<252;i++)a[i>>5]|=value(P[i])<<(i&31);out.push(a);
 }
 return out;
}
const B=[0,1,2,3,4,5], a=lab(B);
function scan(t){
 const Q=[...B.slice(0,t),...Array.from({length:6-t},(_,j)=>6+j)];
 const b=t===6?a:lab(Q),h=Array(253).fill(0);
 for(let i=0;i<a.length;i++)for(let j=t===6?i+1:0;j<b.length;j++){
  let d=0;for(let k=0;k<8;k++)d+=pc(a[i][k]^b[j][k]);h[d]++;
 }
 const lo=h.findIndex(Boolean),hi=h.findLastIndex(Boolean);
 return [t,lo,h[lo],hi,h[hi]];
}
const expected=[[2,120,254016,144,112896],[3,72,36,168,432],[4,56,48,184,384],[5,24,60,220,60],[6,32,5400,216,1800]];
for(let t=2;t<=6;t++)if(scan(t).join()!==expected[t-2].join())throw Error("distance "+t);

const b=lab([0,1,2,3,4,6]);
const ps=[];function rec(a){if(a.length===6){ps.push(a);return}for(let i=0;i<6;i++)if(!a.includes(i))rec([...a,i]);}rec([]);
const perm=(p,x)=>p.reduce((y,j,i)=>y|((x>>i&1)<<j),0);
const N=Array.from({length:12},(_,i)=>new Set(small.filter(x=>pc(x)===3&&(x&1?pentagons[i].has(x^1):!pentagons[i].has(62^x)))));
const A={};let near=0,self=0;
for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++){
 let d=0;for(let k=0;k<8;k++)d+=pc(a[i][k]^b[j][k]);if(d!==24)continue;
 near++;self+=i===j;
 const g=G[Math.floor(i/12)], p=N[i%12];
 const s=ps.filter(f=>[...p].every(y=>p.has(perm(f,y)))&&[...g].every(y=>g.has(perm(f,y)))).length;
 A[s]=(A[s]??0)+1;
}
if(near!==60||self!==60||A[2]!==60)throw Error(JSON.stringify([near,self,A]));

~~~

This is the literal-gauge analogue of the [earlier distinction between a known gauge family and two different gauge families](nemenyi-petersen-both-gauge-families-physical-edge-threshold.md). It also uses [the ten-slab cubic construction](erdos-ten-coordinate-cubic-boolean-gauge.md) and the [prime-power support floor](shannon-prime-power-halfweight-boolean-gauge-junta-obstruction.md). It does not classify larger supports or assert a read budget for actual primes.

## The nearest-neighbor graph is a union of five-cliques

Join signed gauges at distance 24. Only the C₂ orbit is non-isolated. Each gauge in that orbit has exactly **one** weak name: there are 60 distance-24 matches for replacing each specified internal name with a given outsider, hence 360 marked gauges on one support. The C₂ orbit has exactly 360 gauges on that support (30 choices of 2-factor per pentagon), and S₆ is transitive on the orbit, so each has precisely one such mark. Relabeling the weak name to any of the four outsiders preserves the other five names and transports the mark. Every pair of these five choices is at distance 24, and no other neighbor is possible. Thus there are 15,120 disjoint five-cliques and 100,800 isolated vertices per global sign. Different cliques, or any isolated choices, are separated by at least **32**: in the t=5 row the next direct distance after 24 is 40 and the complementary distance is ≥32; the other rows already give ≥32. Equality follows from a same-support distance-32 comparison, which cannot lie inside a clique. Therefore **the clique or isolated label** is recoverable even when 2e+s≤31, as opposed to 23 for the full gauge. This recovers the five shared names in the only ambiguous family.

Keeping the gauge sign, the setwise stabilizer of one five-clique on the ten names is C₂×S₅. Its five-name core is intrinsic as the intersection of the member supports. All permutations of the five locations of the weak name act on the clique. An element that fixes one location must belong to that member's C₂×S₄ stabilizer from the [full-slab tower analysis](https://github.com/eliottcassidy2000/abstract-structures/blob/5d6cb64c20020478ddd6a4eeb4dd474a3f0b0f33/concepts/curvature-and-duality/six-name-cubic-positive-projective-full-slab-towers.md). Its C₂ fixes the weak name because the latter is unique, so acts just on the five core labels. This gives the direct product. As for an individual member, the sign-fixed type repeats abstractly under Aut with a new central bit coming from the S₅ sign, not from the inner image. For the projective clique under slab opposition, add the independent central sign, giving S₅×C₂². Its next group is S₅×AGL(2,2)=S₅×S₄ by the sign-shear calculation; unlike S₄×S₄, the two complete factors have different orders and cannot swap. Thus the *projective clique* completes at rung one, while an individual projective member of the same orbit completes at rung two.

To check the sole extra distance claim, append the following to the replay:
~~~js
let next=252;
for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++){
 let d=0;for(let k=0;k<8;k++)d+=pc(a[i][k]^b[j][k]);
 if(d>24)next=Math.min(next,d);
}
if(next!==40)throw Error("second distance");
~~~
