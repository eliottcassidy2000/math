# Every optimal width-13 XOR bank: count and smallest pool size

In the [six-support XOR model](https://github.com/eliottcassidy2000/math/blob/85364f9638e37db9c088355e2869bd145abcc891/research/gilbreath-fourgram-xor-pools-complete-distance-budget.md), the five hidden gaps give threshold bits, pools are fixed distinct nonempty subsets, and faults affect the pooled **reports**, not shared physical gaps. The complete minimum-distance classification is:

```
required distance d                  1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16
number of optimal labeled banks      1,75,15,877,70,1870,70,810,15,61,1,15,70,70,15,1
least max. number of slots per pool  1,2,3,3,3,3,3,3,3,3,4,4,4,4,4,5
```

In particular, 75 optimal three-pool banks handle one erasure, and **eight** of those use at most two gaps per pool. For one wrong report there are 15 optimal four-pool banks, **12** using at most three gaps per pool. For one wrong report and one erasure the count is 877 optimal six-pool banks, **536** using at most three gaps per pool. A labeled bank treats the five sites as distinct and ignores order of the pool reports.

## Classification by miss graphs

The six disagreement vectors are 17,20,24,28,30,31. The prior rank-five isomorphism sends a pool to its miss set on these six vertices: empty, an edge, or the complement of an edge. A bank of m reports achieves distance d iff each vertex belongs to at most m−d miss sets.

* For odd d=2k+1≤11, m=3k+1. The lower bound 2(m−1) on the total miss incidence exactly equals the available 6k. Thus the bank is the empty miss set and a k-regular graph on six labeled vertices.
* For even d=2k≤10, m=3k. There are three disjoint types. **A:** no empty set, all edges, a k-regular graph. **B:** empty set and 3k−1 edges with maximum degree at most k (total degree deficit two). **C:** empty set, exactly one four-set, and 3k−2 edges; degrees are k−1 on the four-set and k on its complement. The full budget is tight without the empty set, and including it gives only two incidences of slack beyond the edge-only baseline.
* For 12≤d≤16 the higher-incidence bound is tight. Every optimum contains the empty set, all fifteen edges, and exactly the four-sets complementary to the edges of a (d−11)-regular graph. Regularity follows from vertex-by-vertex saturation.

The labeled k-regular counts for k=0,…,5 are 1,15,70,70,15,1. The even types B/C have counts (45,15), (537,270), (990,810), (330,465), (15,45), in order k=1 through 5. The pool-size refinement requires converting each miss back to its physical mask, not merely tracking graph degrees. Small examples are masks 1,16,17 for one erasure and 4,9,13,16 for one lie (low-to-high slots 5 through 9).

```js
const D=[17,20,24,28,30,31];
const pop=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
const miss=new Map, edges=[];
for(let x=1;x<32;x++){
 let s=0;D.forEach((v,i)=>{if(!(pop(v&x)%2))s|=1<<i;});miss.set(s,x);
}
for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)edges.push((1<<i)|(1<<j));
const r=Array.from({length:17},()=>[0,6,0]);
function put(d,B){
 const fan=Math.max(...B.map(pop));r[d][0]++;r[d][1]=Math.min(r[d][1],fan);
 if(d===2&&fan<=2||(d===3||d===4)&&fan<=3)r[d][2]++;
}
const base=[...miss].filter(([s])=>pop(s)<4).map(([,x])=>x);
for(let g=0;g<1<<15;g++){
 const q=pop(g),deg=Array(6).fill(0),E=[];
 for(let i=0;i<15;i++)if(g>>i&1){
  const e=edges[i];E.push(e);for(let j=0;j<6;j++)if(e>>j&1)deg[j]++;
 }
 const l=Math.min(...deg),h=Math.max(...deg),B=E.map(e=>miss.get(e));
 if(l===h){
  put(2*l+1,[miss.get(0),...B]);
  if(l){put(2*l,B);put(11+l,[...base,...E.map(e=>miss.get(63^e))]);}
 }
 if((q+1)%3===0&&h<=(q+1)/3)put(2*(q+1)/3,[miss.get(0),...B]);
 if((q+2)%3===0){
  const k=(q+2)/3; let F=0;
  if(h<=k&&l>=k-1){
   for(let j=0;j<6;j++)if(deg[j]===k-1)F|=1<<j;
   if(pop(F)===4)put(2*k,[miss.get(0),miss.get(F),...B]);
  }
 }
}
if(JSON.stringify(r.slice(1).map(x=>x[0]))!=="[1,75,15,877,70,1870,70,810,15,61,1,15,70,70,15,1]")throw Error("bank counts");
if(JSON.stringify(r.slice(1).map(x=>x[1]))!=="[1,2,3,3,3,3,3,3,3,3,4,4,4,4,4,5]")throw Error("arity counts");
if(r[2][2]!==8||r[3][2]!==12||r[4][2]!==536)throw Error("low arity");
```

Compare the [Berggren tetrahedral fold](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/berggren-tetrahedron-and-pentagonal-rule90-gluing.md) for the related parity-to-graph change of coordinates, [shared-root phases](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/tournament-shared-root-phase-rank.md) for retaining labeled sensors, and the [ten strict physical banks](https://github.com/eliottcassidy2000/math/blob/ee344bd74716f0f6d4c6b124c857deb441704848/research/gilbreath-fourgram-all-ten-optimal-fixed-two-bit-banks.md) for the contrast with unpooled observations. This is a coding result in the wheel model, not a prime-window realization.
