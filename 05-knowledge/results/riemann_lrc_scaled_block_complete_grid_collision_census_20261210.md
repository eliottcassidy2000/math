# Complete grid-collision census for the scaled 1-through-12 runner block

December 10, 2026. The [explicit primitive collision](riemann_lrc_actual_grid_census_phase_collision_20261210.md) belongs to the family V(D,w)={D,2D,…,12D,w} at threshold 1/14. Take gcd(D,w)=1 and thirteen distinct speeds. For a common D and different w, the following is the complete list of nontrivial classes with equal ordinary counts on **every rational grid**, but different isolated phases. Each brace is one class of possible extra speeds.

| D | Classes of w |
|---:|---|
| 4 | {13,39} |
| 5 | {13,26,39,52} |
| 6 | {13,65} |
| 7 | {13,26,39,52,65,78} |
| 8 | {13,39,65} |
| 9 | {13,65}; {26,52} |
| 10 | {13,39} |
| 11 | {13,39} |

Every pair within each listed class has different good-time sets. The only additional pair with the same counts in the common-D family is D=3, w=13 and 26, where the good-time sets themselves agree. The finite census has 37 pairs whose positive-length components coincide; 30 swap at least one isolated phase without changing its denominator census, one has identical sets, and six have different denominator counts. No claim is made about comparing different common blocks.

## Why a finite census suffices

Let A be the good set of the unscaled core {1,…,12}. Its interior contains (1/14,13/168), of length 1/168, and all k/13, k=1,…,12, are strict good points. The core for scale D is the periodic pullback t↦Dt. Let B_w be the gate for the extra speed.

First suppose two extra speeds u<w have equal positive interval components. If w>336, two consecutive projected **entering** edges of the w gate occur strictly inside (1/14,13/168) on the unscaled core. In fact the w entering edges t=(14j+1)/(14w), projected by Dt mod 1, form a translated 1/w-grid because gcd(D,w)=1. Both edges are genuine entering endpoints of positive good components and have to be entering edges of B_u too. Put b=w/gcd(u,w)>1. For a w edge to be shared its numerator 14j+1 must be divisible by b. If gcd(b,14)>1 none are shared. Otherwise consecutive edges in the projected grid have j difference congruent to D^(-1) modulo w, hence their numerators have difference a unit modulo b. Both cannot be shared. Thus w≤336.

Next the two gates disagree on an open interval of length greater than 1/(16(u+w)). At frequency u the Fourier coefficient of B_w is zero, while the absolute coefficient of B_u is sin(π/7)/π>1/8 (for example use the cubic Taylor lower bound for sine). Their L¹ distance is at least this coefficient difference. The combined gates have at most 2(u+w) boundary points, giving the desired interval by pigeonhole. The pulled-back core strict points (j+k/13)/D have gaps at most 2/(13D). If D≥32(u+w)/13, one of those strict points lies in an open interval of disagreement, contradicting equality of the positive components. Thus D≤1651. This finite enclosure uses only phase spacing and a single Fourier coefficient. The replay further shrinks D separately for each pair by using the exact longest gate-disagreement interval.

## Exact replay

Two gates give the same positive components precisely if none of their open disagreement intervals meets the core interior. Isolated points can then occur only at an isolated core point admitted by the gate, or at a touching endpoint of a positive core interval and a gate window. The [unshifted census reconstruction theorem](riemann_lrc_grid_census_interval_tomography_20261210.md) says equal ordinary counts are equivalent to equal positive components and equal isolated denominator counts. The replay checks those two facts, using the half-circle and reflection. All arithmetic products below are below 2^53; the rational endpoint tests use integer cross multiplication.

```js
const result=(()=>{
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
function different(u,w,L){
 const a=Array.from({length:2*u},(_,i)=>(14*(i>>1)+(i%2?13:1))*(L/(14*u)));
 const b=Array.from({length:2*w},(_,i)=>(14*(i>>1)+(i%2?13:1))*(L/(14*w)));
 let i=0,j=0,last=0,out=[];
 while(i<a.length||j<b.length){
  const x=Math.min(a[i]??L,b[j]??L);
  if((i%2)!==(j%2)&&x>last)out.push([last,x]);
  if(a[i]===x)i++;
  if(b[j]===x)j++;
  last=x;
 }
 return out.sort(([a,b],[c,d])=>(d-c)-(b-a));
}
function meets(D,L,a,b){
 a*=D;b*=D;let j=Math.floor(a/L);
 for(;j*L<b;j++)for(const [c,d] of open)
  if((j*L)*Q+c*L < b*Q && (j*L)*Q+d*L>a*Q)return true;
 return false;
}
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
const matches=[],same=[];let tested=0, survivors=0;
for(let u=1;u<=335;u++)for(let w=u+1;w<=336;w++){
 const L=14*(u/gcd(u,w))*w, diff=different(u,w,L);
 const maxD=Math.min(1651,Math.floor(2*L/(13*(diff[0][1]-diff[0][0]))));
 for(let D=u>12?1:2;D<=maxD;D++){
  if(gcd(D,u)!==1||gcd(D,w)!==1)continue;
  tested++;
  if(diff.some(([a,b])=>meets(D,L,a,b)))continue;
  survivors++;
  const [cu,pu]=isolated(D,u),[cw,pw]=isolated(D,w);
  if(cu===cw)(pu===pw?same:matches).push([D,u,w]);
 }
}
return {tested,survivors,matches,same};
})();
const groups=[
 [4,[13,39]], [5,[13,26,39,52]], [6,[13,65]], [7,[13,26,39,52,65,78]],
 [8,[13,39,65]], [9,[13,65]], [9,[26,52]], [10,[13,39]], [11,[13,39]]
];
let expected=[];
for(const [D,ws] of groups)
 for(let i=0;i<ws.length;i++)for(let j=i+1;j<ws.length;j++)
   expected.push([D,ws[i],ws[j]].join());
if(result.tested!==2998487 || result.survivors!==37 ||
   result.matches.map(a=>a.join()).sort().join(";")!==expected.sort().join(";") ||
   JSON.stringify(result.same)!=="[[3,13,26]]")throw Error("classification");
```
