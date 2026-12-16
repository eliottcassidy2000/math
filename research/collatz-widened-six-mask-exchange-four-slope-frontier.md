# Exact four-slope cost curve for the six-mask exchange

Let X be the reference 888-read distance-192 vector, and let the signed exchange δ subtract one at masks {1,9,260} and add one at {5,8,257}. Prescribe the entire read vector DX+Tδ, and write t=T/D. This is the same exchange that [optimizes retention of mask 9 at minimum center cost](https://github.com/eliottcassidy2000/math/blob/b588edad45c6d81017135d3f5abc207676c2c46b/research/weil-collatz-all-powers-four-optimal-mask9-six-phase-clock.md), but here T is externally fixed and can range over the whole feasible line.

**Result.** On both rails, for every integer T with −14D≤T≤10D, the minimum ordinary fresh-center count is **D F(T/D)+O(1)**, with the bounded error uniform in T and in genuine width D=4^h. Here
```
F(t) = max(
  325498/1001    − t/2,
  325333/1001    + t/2,
  1938749/6006   + t,
  955226/3003    + 2t
).
```
The slopes are **−1/2, +1/2, +1, +2**. The breaks are **15/91**, **13249/3003**, and **28297/6006**, approximately 0.165, 4.412, and 4.711. The minimum gives the [unrestricted slope](https://github.com/eliottcassidy2000/math/blob/a8c07512fb3666f4f1fae1fa090c74417aceab25/research/collatz-widened-center-cut-attained-by-integer-period-block.md); t=0 gives the [pinned slope](https://github.com/eliottcassidy2000/math/blob/ec41854bb20bb54802586e45f444cf1afda17620/research/collatz-widened-fixed-mask-vector-linear-center-gap.md). Crucially, the far side of the minimum is **not** just the mirror of the mask-9 shortage: the zero-price mask 257 gets a positive shadow price, first 1/2 and then 1 per read in the certificate. Two distance cuts exclude t outside the stated interval: cut 183 gives 212−2t, cut 436 gives 220+2t.

## Proof

Use the existing normalized center-strip sweep, keeping all mask counts in each physical center type. Each type v has available center count D u_v+O(1); mandatory centers provide D b+O(1). The replay uses integers over Q=9,513,504 for these limits. Reflection preserves all interiors and therefore the limiting inventory on the other rail. The ordinary endpoint price and membership may still differ.

For any nonnegative vector z, the mandatory inventory contributes z·b per D, and each optional bought center pays at most one plus its excess (z·v−1)_+. This gives the affine lower bound
```
z·(X+tδ−b) − Σ_v u_v (z·v−1)_+.
```
The four vectors in the replay (stored as twice their values) give the four displayed lines. The last two explicitly price mask 257, which cost zero in the original cut.

There are exact rational purchase inventories at the endpoints and all three intersections. The integer replay checks every center capacity, every mask quota, and all 1,023 distance cuts at each vertex. Linear interpolation gives a limiting inventory throughout every interval. At actual width multiply this inventory by D, round optional purchases down, and clip them at actual available counts; buy all mandatory centers. Uniformly over the bounded interval, the resulting shortages are O(1) in each mask. Total actual stock suffices to refill those shortages because total stock dilates exactly and the two limiting endpoint vectors fit. Use one additional center per missing product, then apply the same distinct-center CRT lift. This proves the asymptotic for integer T without rounding T itself. This is not an exact finite-width correction, a square-aperture bound, or a Collatz descent argument.

Research lenses: the [triangle capacity atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/triangle-capacity-saturation/thick-fibre-hole-pairing.md) suggests moving tied quotas as a unit; [the endpoint phase obstruction](https://github.com/eliottcassidy2000/math/blob/a0d56c5607ce0fe302f6ffdbf00736310b995c67/01-canon/theorems/THM-2174-endpoint-phase-scale-obstruction.md) separates the slope from phase corrections; the [marked-pentagon transfer test](https://github.com/eliottcassidy2000/abstract-structures/blob/bec554530629c245ba75a327957891ef12e274ef/translations/collatz/marked-pentagon-candidate-support-multigraph.md) motivates tracking physically available read types rather than independent signature counts.

## Exact replay (Node.js)

```js
const Z=[[1,1,0],[21,11,102],[26,11,153],[27,22,51],[126,121,51],[156,121,357],[216,121,969],[336,121,2193],[16,11,51],[36,11,255]];
const A=[1,2,3,4,5,8,9,10,16,18,32,36,48,64,72,80,96,128,144,208,256,257,258,260,386,512,520,530,584,768];
const X=[34,24,48,0,62,14,34,24,0,0,0,96,72,0,24,0,24,24,24,72,0,14,0,34,72,0,24,24,72,72];
const prices=new Map([[3,4],[5,4],[9,2],[36,2],[48,4],[72,4],[208,4],[260,2],[386,4],[768,2]]);
const pop=x=>x.toString(2).replace(/0/g,"").length;
const dot=(a,b)=>pop(a&b)%2;
const gcd=(a,b)=>b?gcd(b,a%b):a;
const inactive=new Set([4,16,18,32,64]);
const cost=a=>prices.get(a)??0;


const lcm=(a,b)=>a/gcd(a,b)*b;
const Q=Z.reduce((q,[a,b])=>lcm(q,242*a),1);
function intervals(neg){
 const s=neg?-1:1,M=neg?1536*242*2000-373421865-12:373421865;
 const by=new Map();
 for(let i=0;i<10;i++)for(let j=1;j<=30;j++){
  let [a,b,d]=Z[i];if(j*a>=31*b){if(j*a===31*b)throw Error('cap equality');continue;}
  const n=j*a*242/b,lo=(Q/(242*a))*((neg?12*(a-b)-d:d)-s*b),hi=lo+(Q/(242*a))*12*b,c=(Q/(242*a))*s*b;
  const ev=by.get(n)??[];ev.push([lo,c,1<<i],[hi,c,1<<i]);by.set(n,ev);
 }
 const es=[]; for(const [n,ev] of by)for(const [a,c,bit] of ev)es.push([a,c,n,bit]);
 es.sort((x,y)=>x[0]-y[0]||x[1]-y[1]);let minD=1;
 for(let i=1;i<es.length;i++)if(es[i][0]>es[i-1][0]) minD=Math.max(minD,Math.ceil((es[i-1][1]-es[i][1])/(es[i][0]-es[i-1][0])));
 const mask=new Map(), out=[];
 for(let i=0;i<es.length;i++){
  const [a,c,n,bit]=es[i];mask.set(n,(mask.get(n)??0)^bit);
  if(i+1===es.length) break;
  const [b,d]=es[i+1];if(a===b&&c===d)continue;
  const active=[...mask].filter(([n,m])=>m!==0);
  if(active.length)out.push({a,c,b,d,active});
 }
 return {out,Q,minD,M}
}
function rate(neg){
 const {out,Q,minD}=intervals(neg);let A0=0n,B0=0n, peak=0, periods=1n;
 for(const {a,b,active} of out){
  peak=Math.max(peak,active.length);
  const G=new Map();
  for(const [n,m] of active)for(let t=0;t<n;t++){let g=gcd(t,n),key=t/g+'/'+n/g;const r=G.get(key)??[0,false];r[0]+=cost(m);r[1]||=m===584;G.set(key,r);}
  let S=0,B=0;for(const [c,f] of G.values())if(f)S+=c;else B+=Math.max(0,c-4);
  A0+=BigInt(b-a)*BigInt(S);B0+=BigInt(b-a)*BigInt(B);
 }
 return {Q,minD,peak,intervals:out.length,S:String(A0),B:String(B0),total:Number(A0+B0)/Q,rate:(1872-Number(A0+B0)/Q)/4,rateNumer:String(1872n*BigInt(Q)-A0-B0)};
}

function inv(){
 const {out,Q}=intervals(0), base=A.map(()=>0), types=new Map(), all=A.map(()=>0);let prem=0, escrows=A.map(()=>0), premium=new Map();
 for(const {a,b,active} of out){
  if(b===a)continue;const G=new Map();
  for(const [n,m] of active)for(let t=0;t<n;t++){const g=gcd(t,n), key=t/g+'/'+n/g;const v=G.get(key)??[];v.push(m);G.set(key,v);}
  for(const ms of G.values()){
   const c=ms.reduce((s,m)=>s+cost(m),0);
   for(const m of ms){if(!A.includes(m))throw Error(String(m));all[A.indexOf(m)]+=b-a;}
   if(ms.includes(584)||c>4){prem+=ms.includes(584)?0:b-a; const vv=A.map(m=>ms.filter(x=>x===m).length),kk=vv.join(); if(!ms.includes(584))premium.set(kk,(premium.get(kk)??0)+b-a);for(const m of ms)base[A.indexOf(m)]+=b-a;}
   else{const v=A.map(m=>ms.filter(x=>x===m).length),key=v.join();types.set(key,(types.get(key)??0)+b-a);}
  }
 }
 return {Q,A,X,base,types:[...types].map(([k,v])=>[k.split(",").map(Number),v]),prem,all,premium:[...premium].map(([k,v])=>[k.split(',').map(Number),v])}
}

const D0=inv(), tt=D0.types.concat(D0.premium), base=D0.base.slice();
for(const [v,u] of D0.premium)v.forEach((n,j)=>base[j]-=n*u);
const delta=A.map(a=>[5,8,257].includes(a)?1:[1,9,260].includes(a)?-1:0);
const P=[[[-1,2],[325498,1001],[[3,2],[5,2],[9,2],[36,1],[48,2],[72,2],[208,2],[260,1],[386,2],[768,1]]],[[1,2],[325333,1001],[[3,2],[5,2],[36,1],[48,2],[72,2],[208,2],[260,1],[386,2],[768,1]]],[[1,1],[1938749,6006],[[3,2],[5,2],[36,1],[48,2],[72,2],[208,2],[257,1],[260,1],[386,2],[768,1]]],[[2,1],[955226,3003],[[3,2],[5,2],[36,1],[48,2],[72,2],[208,2],[257,2],[386,2],[768,1]]]];
const W=[[[-14,1],[103,104,105,106,139,143,147,148,149,154,157,158,159,165,167,168,172,173,174,175,208,209,217,218,219,220,223,228,234,237,238,247,250,251,253,266,271,272,276,278,281,284,285,299,314,315,318,319,320,321,322,324,325,326,327,333,335,336,337,338,339,340,342,343,344,345,347,348,352,355,361,373,374,375,376,377,395,396,397,422,423,428,432,433,436,439,440,442,449,451,452,453,454,456,463,464,465,466,469,470,471,485,486,487,513,516,520,521,522,523,532,544,548,553,554,555,561,562,577,586,587,599,606,611,614,640,641,642,643,644,645,646,647,648,649,650,651,652,653,654,655,656,657,658,659,660,661,662,663,664,665,666,667,668,669,670,671,672,673,674,675,676,677,678,679,680,681,682,683,684,685,686,687,688,689,690,691,692,693,694,695,696,697,698,699,700,701,702,703,704,705,706,707,708,709,710,711,712,713,714,715,716,717,718,719,720,721,722,723,724,725,726,727,728,729,730,731,732,733,734,735,736,737,738,739,740,741,742,743,744,745,746,747,748,749,750,751,752,753,754,755,756,757,758,759,760,761,762,763,764,765,766,767,768,769,770,771,772,773,774,775,776,777,778,779,780,781,782,783,784,785,786,787,788,789,790,791,792,793,794,795,796,797,798,799,800,801,802,803,804,805,806,807,808,809,810,811,812,813,814,815,816,817,818],[[102,69000096],[207,121220352],[404,21992256],[450,188663904],[519,298577664],[528,38101536],[530,161701056],[576,207938016],[585,100077120],[636,24216192]]],[[15,91],[208,209,223,228,234,237,238,247,250,251,253,266,271,272,276,278,281,284,285,299,314,315,319,320,321,322,325,326,327,335,336,338,339,340,342,343,344,345,347,348,352,355,361,373,374,375,376,377,395,396,397,422,423,428,430,431,432,433,436,439,440,442,449,451,452,453,454,456,463,464,465,466,469,470,471,485,486,487,502,507,508,513,516,520,521,522,523,528,532,553,554,555,561,562,577,586,587,599,606,611,614,640,641,642,643,644,645,646,647,648,649,650,651,652,653,654,655,656,657,658,659,660,661,662,663,664,665,666,667,668,669,670,671,672,673,674,675,676,677,678,679,680,681,682,683,684,685,686,687,688,689,690,691,692,693,694,695,696,697,698,699,700,701,702,703,704,705,706,707,708,709,710,711,712,713,714,715,716,717,718,719,720,721,722,723,724,725,726,727,728,729,730,731,732,733,734,735,736,737,738,739,740,741,742,743,744,745,746,747,748,749,750,751,752,753,754,755,756,757,758,759,760,761,762,763,764,765,766,767,768,769,770,771,772,773,774,775,776,777,778,779,780,781,782,783,784,785,786,787,788,789,790,791,792,793,794,795,796,797,798,799,800,801,802,803,804,805,806,807,808,809,810,811,812,813,814,815,816,817,818],[[207,127457352],[404,28856256],[450,179397504],[519,389426400],[527,57579984],[530,26943840],[576,207938016],[585,109343520],[636,24216192]]],[[13249,3003],[208,209,223,228,234,237,238,247,250,251,253,266,271,272,276,278,281,284,285,299,314,315,319,320,321,322,325,326,327,335,336,338,339,340,342,343,344,345,347,348,352,355,361,373,374,375,376,377,395,396,397,422,423,428,430,431,432,433,436,439,440,442,449,451,452,453,454,456,463,464,465,466,469,470,471,485,486,487,502,507,508,513,516,520,521,522,523,528,553,554,555,561,562,577,586,587,599,606,611,614,640,641,642,643,644,645,646,647,648,649,650,651,652,653,654,655,656,657,658,659,660,661,662,663,664,665,666,667,668,669,670,671,672,673,674,675,676,677,678,679,680,681,682,683,684,685,686,687,688,689,690,691,692,693,694,695,696,697,698,699,700,701,702,703,704,705,706,707,708,709,710,711,712,713,714,715,716,717,718,719,720,721,722,723,724,725,726,727,728,729,730,731,732,733,734,735,736,737,738,739,740,741,742,743,744,745,746,747,748,749,750,751,752,753,754,755,756,757,758,759,760,761,762,763,764,765,766,767,768,769,770,771,772,773,774,775,776,777,778,779,780,781,782,783,784,785,786,787,788,789,790,791,792,793,794,795,796,797,798,799,800,801,802,803,804,805,806,807,808,809,810,811,812,813,814,815,816,817,818],[[207,127457352],[404,28856256],[450,179397504],[519,429831072],[527,77782320],[532,5699232],[576,207938016],[585,109343520],[636,24216192]]],[[28297,6006],[208,209,223,228,234,237,238,247,250,251,253,266,271,272,276,278,281,284,285,299,314,315,319,320,321,322,325,326,327,335,336,338,339,340,342,343,344,345,347,348,352,355,361,373,374,375,376,377,395,396,397,422,423,428,430,431,432,433,436,439,440,442,449,451,452,453,454,456,463,464,465,466,469,470,471,485,486,487,502,507,508,513,515,516,520,521,522,523,528,553,554,555,561,562,577,586,587,599,606,611,614,640,641,642,643,644,645,646,647,648,649,650,651,652,653,654,655,656,657,658,659,660,661,662,663,664,665,666,667,668,669,670,671,672,673,674,675,676,677,678,679,680,681,682,683,684,685,686,687,688,689,690,691,692,693,694,695,696,697,698,699,700,701,702,703,704,705,706,707,708,709,710,711,712,713,714,715,716,717,718,719,720,721,722,723,724,725,726,727,728,729,730,731,732,733,734,735,736,737,738,739,740,741,742,743,744,745,746,747,748,749,750,751,752,753,754,755,756,757,758,759,760,761,762,763,764,765,766,767,768,769,770,771,772,773,774,775,776,777,778,779,780,781,782,783,784,785,786,787,788,789,790,791,792,793,794,795,796,797,798,799,800,801,802,803,804,805,806,807,808,809,810,811,812,813,814,815,816,817,818],[[207,127457352],[404,28856256],[450,179397504],[514,2374416],[519,432680688],[527,80631936],[576,207938016],[585,109343520],[636,24216192]]],[[10,1],[208,209,217,218,219,220,223,228,234,237,238,247,250,251,253,259,260,266,271,272,276,278,281,284,285,299,314,315,319,320,321,322,325,326,327,330,335,336,338,339,340,342,343,344,345,347,348,352,355,361,373,374,375,376,377,395,396,397,422,423,428,430,431,432,433,436,439,440,442,447,448,449,451,452,453,454,456,463,464,465,466,469,470,471,485,486,487,502,507,508,513,514,515,516,520,521,522,523,527,528,553,554,555,561,562,577,586,587,599,606,611,614,640,641,642,643,644,645,646,647,648,649,650,651,652,653,654,655,656,657,658,659,660,661,662,663,664,665,666,667,668,669,670,671,672,673,674,675,676,677,678,679,680,681,682,683,684,685,686,687,688,689,690,691,692,693,694,695,696,697,698,699,700,701,702,703,704,705,706,707,708,709,710,711,712,713,714,715,716,717,718,719,720,721,722,723,724,725,726,727,728,729,730,731,732,733,734,735,736,737,738,739,740,741,742,743,745,746,747,748,749,750,751,752,753,754,755,756,757,758,759,760,761,762,763,764,765,766,767,768,769,770,771,772,773,774,775,776,777,778,779,780,781,782,783,784,785,786,787,788,789,790,791,792,793,794,795,796,797,798,799,800,801,802,803,804,805,806,807,808,809,810,811,812,813,814,815,816,817,818],[[207,127457352],[258,7791168],[404,28856256],[450,179397504],[519,482993280],[526,37521792],[576,207938016],[585,109343520],[636,24216192],[744,43110144]]]];
const sum=(a,b)=>a.reduce((s,x,j)=>s+x*b[j],0);
for(const [[sn,sd],[bn,bd],zz] of P){
 const Z=A.map(a=>new Map(zz).get(a)??0);
 const C=tt.reduce((s,[v,u])=>s+u*Math.max(0,sum(Z,v)-2),0);
 const b0=sum(Z,X.map((x,j)=>x*Q-base[j]))-C;
 if(sn*2!==sd*sum(Z,delta)||bd*b0!==bn*2*Q)throw Error("dual");
}
if(sum(A.map(a=>dot(183,a)),X)!==212 || sum(A.map(a=>dot(183,a)),delta)!==-2)throw Error("right boundary");
if(sum(A.map(a=>dot(436,a)),X)!==220 || sum(A.map(a=>dot(436,a)),delta)!==2)throw Error("left boundary");
for(const [[tn,td],full,part] of W){
 const T=tn*(Q/td);if(!Number.isInteger(T))throw Error("width grid");
 const y=full.map(i=>[i,tt[i][1]]).concat(part), cap=base.slice();
 let k=0;
 if(new Set(y.map(t=>t[0])).size!==y.length)throw Error("duplicate type");
 for(const [i,z] of y){const [v,u]=tt[i];if(!Number.isInteger(z)||z<0||z>u)throw Error("type");
  k+=z;v.forEach((n,j)=>cap[j]+=n*z);
 }
 const x=X.map((n,j)=>n*Q+T*delta[j]);
 if(x.reduce((s,n)=>s+n,0)!==888*Q||x[A.indexOf(584)]!==72*Q||x.some((n,j)=>n<0||n>cap[j]||n>D0.all[j]))throw Error("stock");
 for(let s=1;s<1024;s++)if(x.reduce((z,n,j)=>z+n*dot(s,A[j]),0)<192*Q)throw Error("distance");
 const lines=P.map(([[sn,sd],[bn,bd]])=>2*sn*T/sd+bn*(2*Q/bd));
 if(Math.max(...lines)!==2*k)throw Error("primal rate at "+tn+"/"+td);
}

```
