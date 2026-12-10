# Three phase gates are necessary and sufficient on the entire collision family

December 10, 2026. The [complete collision census](riemann_lrc_scaled_block_complete_grid_collision_census_20261210.md) found thirty pairs with equal ordinary rational-grid counts but different good-time sets in the scaled twelve-runner block. To tell apart **every** such pair, three extra phase-gated counts suffice:

    use q=129360, and phases 1/8, 1/5, 2/5.

At phase φ the extra condition is the same closed Lonely Runner gate, ||t−φ||≥1/14, and the base count runs over the ordinary q-grid. Three is optimal even allowing a different grid denominator at each phase. The displayed q is also the smallest possible *common* grid denominator. This says nothing about the number of phases needed outside the classified family.

## Lower bound on the number of readings

Consider just three pairs, listed with their symmetric differences in the first half-circle. Only these points can affect a comparison; the positive good intervals and all other isolated points agree.

| (D,u,w) | u-only positions | w-only positions | Phases in [0,1/2] that distinguish |
|---|---|---|---|
| (5,13,39) | 9/70 | 11/70 | ((4,6] ∪ [14,16))/70 |
| (7,13,26) | 19/98 | 23/98 | ((12,16] ∪ [26,30))/98 |
| (7,26,52) | 17/98, 47/98 | 19/98, 45/98 | ((10,12] ∪ [24,26) ∪ (38,40] ∪ (44,46])/98 |

The last column comes from the excluded open arc of radius 1/14 around the phase; the mirrored points on the second half must also be counted. For example in the last row near 1/2 the excluded arcs of 47/98 and its mirror 51/98 start at 40/98 and 44/98, while those of 45/98 and 53/98 start at 38/98 and 46/98, producing the two stated imbalances. The endpoint inclusions use the closed good gate.

The three informative phase sets are disjoint. In particular at the touching boundaries 12/98 and 26/98 only one of the two rows using denominator 98 is informative. Symmetry extends disjointness to the full circle. Within each pair every differing point has the same reduced denominator; changing q can only delete that entire pair's comparison, not open a new informative phase. Thus one reading addresses at most one of these three pairs, proving the lower bound.

## Lower bound on a common denominator

The pairs for D=4,5,7,8,11 force factors 56,70,98,112,154 respectively, since they have all their differing points at one reduced denominator. These force q to be a multiple of 43120. The D=9 pair (13,65) has differences only at denominators 42 and 126, so also 3|q. This gives q≥129360. At that denominator, the following finite replay verifies coverage by the three indicated phases. It compares only asymmetric isolated points; exact common intervals cancel from the count.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a,Q=388080;
let core=[[0,Q]];
for(let w=1;w<=12;w++){
 const out=[],q=Q/(14*w);
 for(let j=0;j<w;j++)for(const [a,b] of core){
  const A=Math.max(a,(14*j+1)*q),B=Math.min(b,(14*j+13)*q);
  if(A<=B)out.push([A,B]);
 }
 core=out;
}
const open=core.filter(([a,b])=>a<b);
function isolated(D,w){
 const L=Q*D, den=14*w, P=new Set(),H=new Map();
 function put(a,b){const g=gcd(a,b);let A=a/g,B=b/g,key=A+"/"+B;
  if(!P.has(key)){P.add(key);H.set(B,(H.get(B)||0)+1);}
 }
 for(let i=0;2*i<D;i++)for(const [a0,b0] of core){
  const a=a0+i*Q,b=b0+i*Q;if(a*2>L)break;
  if(a===b){const x=(a*w)%L;if(14*x>=L&&14*x<=13*L)put(a,L);continue;}
  // A positive core interval can yield a singleton only at a touching gate end.
  if((a*den)%L===0 && ((a*den/L)%14)===13)put(a,L);
  if((b*den)%L===0 && ((b*den/L)%14)===1)put(b,L);
 }
 return [[...H].sort(([a],[b])=>a-b).join(";"),[...P].sort().join(";")];
}

const groups=[
 [4,[13,39]], [5,[13,26,39,52]], [6,[13,65]], [7,[13,26,39,52,65,78]],
 [8,[13,39,65]], [9,[13,65]], [9,[26,52]], [10,[13,39]], [11,[13,39]]
];
const q=129360, phases=[[1,8],[1,5],[2,5]];
function points(D,w){
 return isolated(D,w)[1].split(";").filter(Boolean);
}
function contribute(X,[a,b],q){
 let total=0;
 for(const x of X){
  const [u,v]=x.split("/").map(Number);
  if(q%v)continue;
  for(const j of [u,v-u]){
   const d=(j*b-a*v+v*b)%(v*b);
   if(14*d>=v*b&&14*d<=13*v*b)total++;
  }
 }
 return total;
}
let tested=0;
for(const [D,ws] of groups)for(let i=0;i<ws.length;i++)for(let j=i+1;j<ws.length;j++){
 const U=points(D,ws[i]),V=points(D,ws[j]);
 const A=U.filter(x=>!V.includes(x)), B=V.filter(x=>!U.includes(x));
 if(!phases.some(φ=>contribute(A,φ,q)!==contribute(B,φ,q)))
  throw Error("undistinguished pair "+[D,ws[i],ws[j]]);
 tested++;
}
if(tested!==30)throw Error("wrong collision list");
```
