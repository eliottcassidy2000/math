# Greedy ramp packing forces 478 distinct misses at width 100,000

The [eight-phase wheel certificate](https://github.com/eliottcassidy2000/math/blob/2c5e5b85a459232af807afda1871a307d729a8ba/research/gilbreath-seven-prime-wheel-eight-interior-phase-defect-bound.md) packs 16 disjoint unit-extinction windows per ramp period, forcing 318 bad labels at q=100,000 if the scale is coprime to 15 and omits any pair of {7,11,13,17,19,23,29}. Repacking just the three longest wheels improves the common lower bound to **478**. Thus at q=100,000 the six-factor restriction survives **477** missed labels. For arbitrary q the new schedules in particular give the common lower bound 48q/10005−56. These are wheel obstructions, not assertions of prime occurrence or a sharp defect density.

## Pack whole windows rather than preassigning equally-spaced starts

For a wheel P=15ab, let a bare interval [h,e] mean that an arbitrary starting height and starting unit at time h cannot walk through all unit labels up to time e. The reflected interval [P−e−2,P−h−2] is then also impossible without a bad label, as in the previous proof. Restrict the direct intervals to e≤floor((P−3)/2), so their reflections cannot overlap the first half.

On the three longest wheels, start each direct interval immediately after the preceding one, and walk until extinction. The starts are not fixed in advance. This greedy search maximizes the number of individual disjoint bare certificates within that first-half restriction: if an interval [h,e] forces a defect, any extension to an earlier start with the same end also forces a defect. Thus the first available start has an earliest possible end. This does not claim optimality among all weighted, overlapping, or matched-boundary certificates.

| pair | P | direct windows | reflected windows | misses per period across both ramps |
|---|---:|---:|---:|---:|
| 17,29 | 7395 | 14 | 14 | 56 |
| 19,29 | 8265 | 14 | 14 | 56 |
| 23,29 | 10005 | 12 | 12 | 48 |

Keep the earlier eight direct plus eight reflected windows on all 18 smaller wheels. For each pair let E be the sorted list of right endpoints of all its retained windows. The number of distinct bad labels forced across the two ramps is at least
```
2 ( |E| floor(q/P) + #{e in E : e < q mod P} ).
```
The two ramps use disjoint indices t₀ through t_(q−1), counted from opposite endpoints. The reflected windows stay disjoint inside each period, and the chosen periods are disjoint. As in the original argument, **take the minimum over omitted pairs**, not the sum of the wheel bounds. The slowest wheel at q=100,000 is (23,29), with 478, while (19,23) gives 488. For all rows 2|E|/P≥48/10005 and 2|E|≤56, proving the general affine lower bound.

```js
function bare(ps,cap,start=0){
 const P=ps.reduce((a,b)=>a*b,1),N=BigInt(P),one=1n,mask=(one<<N)-one;
 let U=0n;for(let t=P-1;t>=0;t--)U=(U<<one)|BigInt(+ps.every(p=>t%p));
 const sh=Array.from({length:P},(_,v)=>BigInt(2*v%P)),rest=sh.map(x=>N-x);
 let A=Array(P).fill(U),G=Array(P).fill(0n);
 for(let q=1;q<=cap;q++){
  let alive=false,h=(start+q)%P;
  for(let v=0;v<P;v++){
   let a=v+h,b=v-h;if(a>=P)a-=P;if(b<0)b+=P;
   const z=A[a]|A[b],w=(((z<<sh[v])|(z>>rest[v]))&mask)&U;
   G[v]=w;if(w)alive=true;
  }
  if(!alive)return q;[A,G]=[G,A];
 }
 return null;
}
const rows=[[7,11,37,48,46,38,35,48,50,37],[7,13,37,37,61,48,35,38,61,48],[7,17,37,38,61,48,35,37,61,48],[7,19,37,48,61,38,35,48,61,37],[7,23,37,48,61,37,35,48,61,38],[7,29,37,37,61,48,35,38,61,48],[11,13,82,62,70,60,82,70,54,70],[11,17,86,77,90,72,83,62,54,60],[11,19,97,72,54,77,83,60,90,62],[11,23,97,60,54,62,83,72,90,77],[11,29,97,62,90,60,83,77,54,72],[13,17,90,151,112,117,102,78,112,88],[13,19,127,126,112,151,102,88,138,78],[13,23,144,88,112,78,102,126,138,162],[13,29,144,78,138,88,102,162,112,126],[17,19,184,173,179,144,226,204,144,163],[17,23,178,191,212,217,237,242,226,153],[17,29,202,303,282,279,300,213,224,304],[19,23,232,259,247,264,229,249,265,242],[19,29,288,280,338,306,317,295,318,280],[23,29,349,338,420,365,377,402,333,468]];

const dense=[[17,29,7395,[[0,202],[203,457],[458,681],[682,979],[980,1227],[1228,1464],[1465,1748],[1749,1992],[1993,2242],[2243,2548],[2549,2739],[2740,2952],[2953,3218],[3219,3454]]],[19,29,8265,[[0,288],[289,573],[574,840],[841,1102],[1103,1389],[1390,1687],[1688,1986],[1987,2283],[2284,2556],[2557,2850],[2851,3129],[3130,3412],[3413,3696],[3697,4016]]],[23,29,10005,[[0,349],[350,928],[929,1272],[1273,1602],[1603,1963],[1964,2368],[2369,2861],[2862,3280],[3281,3673],[3674,4017],[4018,4414],[4415,4759]]]];
const packed=new Map(dense.map(([a,b,P,W])=>[a+","+b,W]));
const q=100000, totals=[];
for(const [a,b,...L] of rows){
 const P=15*a*b, W=packed.get(a+","+b)??L.map((l,i)=>{const h=Math.floor(i*P/8);return [h,h+l];});
 const all=[];
 for(const [h,e] of W){
  if(bare([3,5,a,b],e-h,h)!==e-h)throw Error("bad window "+[a,b,h,e]);
  all.push([h,e],[P-e-2,P-h-2]);
 }
 all.sort((x,y)=>x[0]-y[0]);
 if(all.some(([h,e],i)=>h<0||e>=P||(i&&h<=all[i-1][1])))throw Error("overlap");
 if(2*all.length*10005<48*P||2*all.length>56)throw Error("linear envelope");
 totals.push(2*(all.length*Math.floor(q/P)+all.filter(([h,e])=>e<q%P).length));
}
if(Math.min(...totals)!==478||totals.at(-1)!==478||totals.at(-3)!==488)throw Error("100000 count");
```
