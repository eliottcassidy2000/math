# Sharp mask-9 retention at optimal widened Collatz center cost

In the grouped physical-product center model require length 888D and distance 192D, excluding the 72D mandatory mask-584 centers from the price. At D=256 the optimum is 83,224 extra centers on plus and 83,222 on minus, as independently found [here](https://github.com/eliottcassidy2000/math/blob/3d645c531022052e41affeea50977c6351d403c7/research/collatz-widened-center-cut-sharp-slope-and-new-integer-optima.md). **At those costs the maximum number of mask-9 reads is 8,663 plus and 8,662 minus.** The old fixed profile asks for 8,704; pinning it requires at least 83,245 plus and 83,243 minus. One six-mask trade suffices: remove one each of masks 1,9,260 and add one each of 5,8,257, repeated 41 or 42 times respectively. The witnesses pass all distance constraints and use distinct products.

## Second cut price

Write p for the [original price](https://github.com/eliottcassidy2000/math/blob/14cae0279a53ba57a9e2dd5a826dab4c18f17471/research/collatz-widened-exact-center-budgets-at-4-16-64.md), so p·x ≥ 1872D. Set P=p/2+1_(mask=9). Write H for the price P on all mandatory stock plus the sum of max(0,P(r)−2) over nonmandatory center stocks r. Then every k-center bank has 936D+x_9 ≤ P·x ≤ 2k+H. For the old fixed vector, P·x−H is 166489 on plus and 166486 on minus. Comparing with twice the optimal costs forces precisely the reductions above, which the integer witnesses attain.

## Infinite exact transfer

Set T=9,513,504. Each step D→D+T from D=256+jT, j≥0, adds exactly the homogeneous full-inventory census multiplied by T: the affine normalized endpoints move by integer amounts, and their relative ordering has stabilized at D=256 (checked below). For each center interval and reduced denominator q the count increment is its length increment times Euler's totient of q. Separating the actual mandatory stocks is part of the same inventory count. The exact homogeneous bank gains 321,890,976 mask-9 reads for 3,092,748,912 extra centers. It attains both prices, so appending it to the D=256 witnesses transfers **both** sharp optima, including at genuine D=4^h with h≡4 mod 990. Compare the independent [primary-cost period block](https://github.com/eliottcassidy2000/math/blob/a8c07512fb3666f4f1fae1fa090c74417aceab25/research/collatz-widened-center-cut-attained-by-integer-period-block.md). This concerns the grouped read model, not Collatz descent.

## Exact replay (Node.js)

```js
const Z=[[1,1,0],[21,11,102],[26,11,153],[27,22,51],[126,121,51],[156,121,357],[216,121,969],[336,121,2193],[16,11,51],[36,11,255]];
const A=[1,2,3,4,5,8,9,10,16,18,32,36,48,64,72,80,96,128,144,208,256,257,258,260,386,512,520,530,584,768];
const X=[34,24,48,0,62,14,34,24,0,0,0,96,72,0,24,0,24,24,24,72,0,14,0,34,72,0,24,24,72,72];
const weights=[[1,12],[2,4],[4,9],[8,8],[16,5],[32,14],[64,7],[128,14],[146,7],[256,8],[383,3],[512,11],[520,2],[778,2],[779,5],[783,1],[957,1]];
const prices=new Map([[3,4],[5,4],[9,2],[36,2],[48,4],[72,4],[208,4],[260,2],[386,4],[768,2]]);
const pop=x=>x.toString(2).replace(/0/g,"").length;
const dot=(a,b)=>pop(a&b)%2;
const gcd=(a,b)=>b?gcd(b,a%b):a;
const inactive=new Set([4,16,18,32,64]);
const cost=a=>prices.get(a)??0;

function integerCensus(neg,D) {
 const s=neg?-1:1, M=neg?1536*242*2000-373421865-12:373421865; const phases=new Map();const lcm=(a,b)=>a/gcd(a,b)*b;
 const den=Z.reduce((t,[a])=>lcm(t,242*a),1);
 Z.forEach(([a,b,d],i)=>{const g=242*a/b;const L=D*(neg?12*(a-b)-d:d)*(den/(242*a))+(1-D)*s*(den/g)+((D*M%242+242)%242)*(den/242);
 for(let j=1;j<=30;j++){let n=j*g;if(n>=31*242)continue;
 if(!phases.has(n))phases.set(n,[]);
 phases.get(n).push([i,L,L+12*D*(den/g)]);}});
 const bs=[...new Set([...phases.values()].flatMap(z=>z.flatMap(([i,l,r])=>[l,r])))].sort((a,b)=>a-b);
 const T=new Map(),base=A.map(()=>0);
 const div=[...new Set([...phases.keys()].flatMap(n=>Array.from({length:n},(_,i)=>i+1).filter(i=>n%i===0)))];const Q=div.map(d=>{let F=[1],z=d;for(let p=2;p<=z;p++){if(z%p===0){F.push(...F.map(u=>-u*p));while(z%p===0)z/=p;}}return [d,F];});
 for(let k=1;k<bs.length;k++){
 const w=bs[k]-bs[k-1], m=(bs[k]+bs[k-1])/2, byn=[...phases].map(([n,aa])=>[n,aa.reduce((t,[i,l,r])=>t+((l<=m&&m<r)?1<<i:0),0)]).filter(([n,a])=>a);
 for(const [d,F] of Q){let ct=0;for(const e of F){let den0=den*Math.abs(e);ct+=Math.sign(e)*(Math.ceil(bs[k]*d/den0)-Math.ceil(bs[k-1]*d/den0));}if(ct<=0)continue;
 const r=A.map(()=>0);let anchor=false;
 for(const [n,a] of byn)if(n%d===0){r[A.indexOf(a)]++;if(a===584)anchor=true;}
 if(anchor)r.forEach((v,i)=>base[i]+=ct*v);
 else if(r.some(Boolean)){const key=r.join();T.set(key,(T.get(key)||0)+ct)}
 }}
 const types=[...T].map(([k,v])=>[k.split(",").map(Number),v]);
 return {A,base,types,price:A.map(cost),seeded:base.reduce((t,v,i)=>t+v*cost(A[i]),0),bonus:types.reduce((t,[r,v])=>t+v*Math.max(0,r.reduce((s,u,i)=>s+u*cost(A[i]),0)-4),0),neg,den,D};
}
function fluid(neg) {
 const phases=new Map();const lcm=(a,b)=>a/gcd(a,b)*b;
 const den=Z.reduce((t,[a])=>lcm(t,242*a),1);
 Z.forEach(([a,b,d],i)=>{const g=242*a/b;const L=(neg?12*(a-b)-d:d)*(den/(242*a))-(neg?-1:1)*(den/g);
 for(let j=1;j<=30;j++){let n=j*g;if(n>=31*242)continue;
 if(!phases.has(n))phases.set(n,[]);
 phases.get(n).push([i,L,L+12*(den/g)]);}});
 const bs=[...new Set([...phases.values()].flatMap(z=>z.flatMap(([i,l,r])=>[l,r])))].sort((a,b)=>a-b);
 const T=new Map(),base=A.map(()=>0);
 const div=[...new Set([...phases.keys()].flatMap(n=>Array.from({length:n},(_,i)=>i+1).filter(i=>n%i===0)))];const Q=div.map(d=>[d,Array.from({length:d},(_,i)=>i).filter(i=>gcd(i,d)===1).length]);
 for(let k=1;k<bs.length;k++){
 const w=bs[k]-bs[k-1], m=(bs[k]+bs[k-1])/2, byn=[...phases].map(([n,aa])=>[n,aa.reduce((t,[i,l,r])=>t+((l<=m&&m<r)?1<<i:0),0)]).filter(([n,a])=>a);
 for(const [d,ct] of Q){
 const r=A.map(()=>0);let anchor=false;
 for(const [n,a] of byn)if(n%d===0){r[A.indexOf(a)]++;if(a===584)anchor=true;}
 if(anchor)r.forEach((v,i)=>base[i]+=w*ct*v);
 else if(r.some(Boolean)){const key=r.join();T.set(key,(T.get(key)||0)+w*ct)}
 }}
 const types=[...T].map(([k,v])=>[k.split(",").map(Number),v]);
 return {A,base,types,price:A.map(cost),seeded:base.reduce((t,v,i)=>t+v*cost(A[i]),0),bonus:types.reduce((t,[r,v])=>t+v*Math.max(0,r.reduce((s,u,i)=>s+u*cost(A[i]),0)-4),0),neg,den};
}

function checkStock(g,x,y,k,D){
 if(y.reduce((s,v)=>s+v,0)!==k||x.reduce((s,v)=>s+v,0)!==888*D
 || x.some(v=>v<0||!Number.isSafeInteger(v))||x[A.indexOf(584)]!==72*D)throw Error("budget");
 const stock=g.base.slice();
 y.forEach((v,j)=>{const [t,u]=g.types[j];if(!Number.isSafeInteger(v)||v<0||v>u)throw Error("purchase");t.forEach((a,i)=>stock[i]+=v*a);});
 if(x.some((v,i)=>v>stock[i]))throw Error("stock");
 for(let b=1;b<1024;b++)if(x.reduce((s,v,i)=>s+v*dot(b,A[i]),0)<192*D)throw Error("distance");
}
const WX=[321890976,228324096,456648192,0,591405408,134757216,321890976,228324096,0,0,0,913296384,684972288,0,228324096,0,228324096,228324096,228324096,684972288,0,134757216,0,321890976,684972288,0,228324096,228324096,684972288,684972288];
const FULL=[191,193,204,205,277,282,287,331,337,345,353,362,367,386,387,388,394,397,398,440,484,493,552,621,622,623,629,635,639,640,690,703,704,705,706,714,722,739,740,776];
const PART=new Map([[215,19704960],[415,103021776],[482,207196704],[574,7232808],[605,426102072],[630,26943840],[634,9679824],[716,61158240],[728,14702688],[815,24216192]]);
const g=fluid(0),gm=fluid(1),d=g.den;
const y=g.types.map(([r,u],i)=>r.reduce((t,v,k)=>t+v*g.price[k],0)>4||FULL.includes(i)?u:PART.get(i)||0);
const costD=d/2002*650831;
checkStock(g,WX,y,costD,d);
const kmap=new Map(g.types.map(([r],i)=>[r.join(),[g.types[i][1],y[i]]]));
if(gm.types.some(([r,u])=>kmap.get(r.join())?.[0]!==u)||gm.types.length!==g.types.length)throw Error("fluid reflection");
checkStock(gm,WX,gm.types.map(([r])=>kmap.get(r.join())[1]),costD,d);
if(g.seeded+g.bonus+4*costD!==1872*d)throw Error("fluid lower");

const W=[{"D":256,"neg":0,"k":83224,"slack":2,"x":[8663,6144,12288,0,15913,3625,8663,6144,0,0,0,24576,18432,0,6144,0,6144,6144,6144,18432,0,3625,0,8663,18432,0,6144,6144,18432,18432],"y":[[135,1],[136,1],[141,2],[142,2],[155,8],[156,6],[220,4532],[222,1],[223,2],[227,1],[228,3],[231,3],[232,4],[235,7],[242,7],[244,10],[245,9],[251,10],[252,9],[257,13],[259,21],[260,19],[263,21],[276,19],[280,20],[281,18],[286,39],[288,38],[291,38],[293,79],[299,39],[305,77],[325,1],[326,4],[327,5],[328,1],[329,10],[330,1],[331,1],[332,10],[333,10],[334,2],[335,18],[338,1],[340,2],[341,4],[342,4],[343,37],[344,2],[345,4],[346,28],[347,26],[349,3],[351,5],[352,5],[353,5],[359,6],[362,6],[363,5],[364,8],[366,42],[367,8],[368,8],[369,83],[370,84],[371,11],[373,12],[374,17],[375,15],[376,22],[377,33],[382,11],[383,68],[385,11],[386,95],[392,85],[394,166],[395,126],[396,375],[399,91],[403,183],[410,122],[411,365],[413,777],[438,2048],[454,2],[455,2],[456,12],[457,11],[458,141],[459,141],[460,2],[461,26],[462,2],[463,2],[464,26],[465,26],[466,1463],[467,1463],[468,4],[469,53],[474,6],[475,51],[476,8],[477,6],[478,77],[479,79],[481,10],[482,103],[483,8],[484,6],[485,76],[486,79],[489,11],[490,101],[491,14],[492,16],[495,16],[503,16],[504,153],[505,24],[506,26],[507,250],[508,249],[509,4827],[510,20],[511,205],[512,38],[513,38],[514,499],[515,498],[516,51],[520,49],[522,76],[523,75],[526,99],[530,150],[544,50],[545,298],[546,665],[548,31],[549,31],[550,2099],[564,1],[565,8],[566,10],[567,591],[568,590],[569,2],[570,15],[571,1181],[572,2],[573,2],[574,16],[575,15],[576,3],[577,32],[582,3],[583,32],[584,4],[585,6],[586,48],[587,46],[588,7],[589,62],[590,4],[591,6],[592,90],[593,88],[596,7],[597,63],[598,65],[599,64],[600,644],[601,644],[603,9],[607,9],[608,179],[611,12],[612,129],[613,129],[614,1289],[615,10479],[616,129],[617,129],[618,773],[622,257],[623,2579],[624,258],[627,1243],[630,516],[631,2837],[632,774],[636,387],[637,1160],[643,1],[644,7],[645,7],[646,1],[647,15],[648,1],[649,1],[650,14],[651,14],[652,4],[653,26],[656,3],[657,27],[658,4],[659,4],[660,42],[661,42],[662,5],[663,56],[664,5],[665,4],[667,5],[668,57],[669,9],[673,11],[674,111],[675,9],[677,9],[678,9],[679,83],[680,82],[681,12],[682,110],[683,12],[684,12],[685,15],[688,16],[690,24],[691,25],[692,34],[695,50],[697,220],[698,438],[701,494],[702,494],[704,16],[705,100],[707,22],[708,439],[709,878],[712,5358],[713,25],[714,50],[715,33],[716,100],[724,1711],[735,1316],[736,7900],[751,24],[752,23],[753,232],[754,233],[757,46],[758,466],[763,62],[764,620],[767,46],[768,46],[769,466],[770,466],[771,94],[772,930],[775,94],[776,930],[777,140],[778,140],[781,186],[782,1862],[783,279],[785,558],[791,124],[792,1242],[803,373],[811,651]]},{"D":256,"neg":1,"k":83222,"slack":0,"x":[8662,6144,12288,0,15914,3626,8662,6144,0,0,0,24576,18432,0,6144,0,6144,6144,6144,18432,0,3626,0,8662,18432,0,6144,6144,18432,18432],"y":[[120,8],[163,195],[164,593],[174,9085],[188,4],[191,7],[204,10],[230,20],[275,10],[276,10],[277,10],[278,18],[281,4],[282,37],[283,4],[284,28],[285,26],[293,73],[295,8],[296,83],[297,84],[306,11],[308,111],[309,11],[318,375],[325,154],[333,365],[334,1552],[358,2048],[374,2],[375,12],[376,141],[377,141],[378,26],[379,26],[380,26],[381,1463],[382,1463],[383,53],[390,103],[391,76],[392,79],[394,11],[407,16],[409,26],[412,5575],[415,38],[416,38],[417,499],[418,498],[447,50],[449,665],[469,8],[470,10],[471,591],[472,590],[473,15],[474,93],[475,16],[476,15],[477,32],[480,3],[481,32],[482,6],[485,7],[486,62],[487,6],[488,90],[489,88],[492,7],[493,63],[494,65],[495,644],[496,644],[497,11568],[504,24],[505,129],[506,129],[507,1289],[509,129],[510,129],[511,773],[512,1289],[513,1289],[515,257],[516,2579],[517,258],[520,1241],[523,516],[524,260],[530,1160],[536,7],[537,15],[538,14],[539,14],[540,4],[541,26],[543,27],[544,42],[545,42],[546,56],[547,5],[548,57],[549,64],[550,9],[553,12],[554,111],[555,9],[556,9],[557,9],[558,83],[559,82],[560,12],[561,110],[562,12],[565,16],[567,24],[568,25],[569,34],[572,50],[574,220],[575,438],[576,2193],[577,4390],[581,16],[582,100],[584,22],[585,438],[586,878],[589,1103],[590,25],[591,50],[592,33],[593,100],[594,987],[595,1317],[596,1975],[597,66],[598,2633],[601,3621],[612,1316],[628,24],[629,23],[630,232],[631,233],[634,46],[640,62],[641,620],[644,46],[645,46],[646,466],[647,466],[648,94],[649,930],[652,94],[653,930],[654,140],[655,140],[658,186],[660,279],[662,558],[668,124],[669,1242],[680,373],[688,651],[692,1],[693,7],[694,1],[695,1],[696,1],[698,3],[699,4],[700,4],[701,5],[702,4],[704,5],[707,12],[708,15],[709,1],[710,2],[711,2],[712,2],[713,3],[716,4],[717,4],[720,9],[721,12],[722,2],[723,12],[724,2],[725,2],[726,2],[727,4],[730,6],[731,8],[732,6],[733,10],[734,8],[735,6],[738,1],[739,4],[740,4],[741,1],[742,1],[743,1],[744,2],[747,1],[749,2],[750,3],[752,5],[756,6],[759,8],[765,1],[766,2],[767,3],[768,3],[772,9],[775,1],[776,1],[778,2],[779,2],[784,6]]}];
for(const r of W){
 const g=integerCensus(r.neg,r.D),Y=Array(g.types.length).fill(0);
 for(const [i,v] of r.y)Y[i]=v;
 checkStock(g,r.x,Y,r.k,r.D);
 if (Math.ceil((1872*r.D-g.seeded-g.bonus)/4)!==r.k)throw Error("cut lower");
 // Multiply the pinned dual by two to eliminate denominators.
 const P=A.map((a,i)=>a===9?2:g.price[i]/2);
 const f=r=>r.reduce((t,v,i)=>t+v*P[i],0);
 const pinned=256*f(X)-f(g.base)-g.types.reduce((t,[w,u])=>t+u*Math.max(0,f(w)-2),0);
 if(pinned!==(r.neg?166486:166489))throw Error("pinned certificate");
 if (r.x[A.indexOf(9)]!==34*256-(pinned-2*r.k))throw Error("sharp mask-9 cap");
 const pg=fluid(r.neg);
 const H=f(pg.base)+pg.types.reduce((t,[p,u])=>t+u*Math.max(0,f(p)-2),0);
 if(H!==936*d+WX[A.indexOf(9)]-2*costD)throw Error("secondary slope");
 const s=r.neg?-1:1;
 const ends=Z.flatMap(([a,b,c])=>{const g=242*a/b, L=(r.neg?12*(a-b)-c:c)*(d/(242*a))-s*(d/g);return [[L,s*(d/g)],[L+12*(d/g),s*(d/g)]]});
 for(const [a,b] of ends)for(const [c,e] of ends)if(a<c&&256*(c-a)+e-b<=0)throw Error("not stabilized from 256");
}
console.log("verified",costD,W.map(r=>r.k));
```
