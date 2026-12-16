# Exact cost of fixing the mask vector above the center cut

On either widened rail, the reference distance-192 vector X from the [finite center census](https://github.com/eliottcassidy2000/math/blob/14cae0279a53ba57a9e2dd5a826dab4c18f17471/research/collatz-widened-exact-center-budgets-at-4-16-64.md) costs **(650996/2002)D+O(1)** fresh centers if read counts are held at DX. This is **15D/182+O(1)** more than the moving optimum, whose [exact slope is 650831/2002](https://github.com/eliottcassidy2000/math/blob/a8c07512fb3666f4f1fae1fa090c74417aceab25/research/collatz-widened-center-cut-attained-by-integer-period-block.md). In particular, filling all [forced and premium inventory without waste](https://github.com/eliottcassidy2000/math/blob/99d337a80611e192a1531e45461ad16d41e14ecc/research/collatz-widened-forced-and-premium-centers-zero-price-waste.md) is necessary but not enough: a price-four layer cannot repair the fixed vector at the optimal slope.

## The missing mask

Under DX, mask 9 requires 34D products. The full forced-plus-premium inventory supplies only (34−15/91)D+O(1). There are no price-four centers with mask 9 in the interior inventory, so at most O(1) such centers can occur at endpoints. Mask 9 has price two. Consequently each other required read of mask 9 must use a center of total price two, and that center carries only one copy. It contributes two rather than four to the original price ledger. Charging this shortfall atop the cut gives at least (15/91)D/2−O(1) additional centers. Discarding a premium center or wasting other price cannot offset the deficit, as those terms have the same sign. This accounts for the separately certified [21-center pinned penalty at width 256](https://github.com/eliottcassidy2000/math/blob/3ee5d050b1ed193b42cc33a632fdec2f0261517b/research/collatz-widened-center-attainment-256-1024-4096-and-exact-slope.md).

The calculation sweeps the complete center inventory, including masks with zero price. Rational intervals are normalized as P/n, and on each interval the center stock is a 1-periodic union of active grids. Per-residue counts differ from interval length by less than one, giving the O(1) correction for any fixed aggregate of types. Reflection preserves the interior inventory for the minus rail. With common denominator Q=9,513,504, the forced-plus-premium mask-9 count has numerator 321,890,976, the price-four mask-9 count has numerator zero, and the requirement has numerator 323,459,136.

## Matching fixed upper bound and a smaller independent witness on the moving face

The fixed-vector certificate buys 107 inventory types of price at most four, plus all premium and forced inventory. It uses price-two centers to fill the exact remaining mask-9 quota, all other purchases having price four. The limiting purchase rate is 650996/2002. The replay checks all stock coordinates in integer units Q, and the width-transfer argument below applies with x=QX. Thus the mask-9 price defect gives the entire penalty in the leading rate, not just one of several costs.

The replay below also verifies a witness using just **40 price-four types**, as well as all forced and premium types. The rational read vector changes six coordinates, by 15/91 per width unit: subtract at 1, 9, 260 and add at 5, 8, 257. Mask 9 is exactly filled by forced and premium stock. Integer arithmetic verifies all 1,023 distance cuts and the exact center price. To transfer this limiting certificate to any width D=qQ+r, use the integer read vector qx+rX. Apply the stock dilation theorem; the purchased limiting inventory, rounded down and clipped to available stock type by type, misses only O(1) products. Fill each from remaining true stock. This independently gives the exact leading slope, not an assertion about the finite correction.

This is the ordinary-prime grouped-center model, not a factor-aperture bound or a descent theorem. The [marked pentagon atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/bec554530629c245ba75a327957891ef12e274ef/translations/collatz/marked-pentagon-candidate-support-multigraph.md) is a parallel example where counts of available signatures alone cannot replace inventories of physically distinct reads.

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

function inv(full=false){
 const {out,Q}=intervals(0), base=A.map(()=>0), types=new Map(), all=A.map(()=>0);let prem=0, escrows=A.map(()=>0);
 for(const {a,b,active} of out){
  if(b===a)continue;const G=new Map();
  for(const [n,m] of active)for(let t=0;t<n;t++){const g=gcd(t,n), key=t/g+'/'+n/g;const v=G.get(key)??[];v.push(m);G.set(key,v);}
  for(const ms of G.values()){
   const c=ms.reduce((s,m)=>s+cost(m),0);
   for(const m of ms){if(!A.includes(m))throw Error(String(m));all[A.indexOf(m)]+=b-a;}
   if(ms.includes(584)||c>4){prem+=ms.includes(584)?0:b-a;for(const m of ms)base[A.indexOf(m)]+=b-a;}
   else if(c===4||(full&&c<4)){const v=A.map(m=>ms.filter(x=>x===m).length),key=v.join();types.set(key,(types.get(key)??0)+b-a);}
  }
 }
 return {Q,A,X,base,types:[...types].map(([k,v])=>[k.split(",").map(Number),v]),prem,all}
}

const {base,types,prem}=inv();
const y=[[21,395799096],[31,120120],[32,240240],[49,343200],[50,686400],[54,1372800],[55,137280],[56,1372800],[58,205920],[63,2745600],[65,1552320],[71,4118400],[74,3397680],[76,6795360],[78,13970880],[80,4656960],[86,85014336],[92,207196704],[95,3801600],[105,7603200],[106,760320],[115,78008832],[118,6735168],[124,426599712],[125,21541344],[128,14370048],[129,47900160],[131,9679824],[132,47900160],[133,26943840],[134,19160064],[141,18347472],[144,97853184],[145,2471040],[147,293559552],[148,30579120],[150,163088640],[151,110167200],[152,81544320],[158,24216192]], x=[321890976,228324096,456648192,0,591405408,134757216,321890976,228324096,0,0,0,913296384,684972288,0,228324096,0,228324096,228324096,228324096,684972288,0,134757216,0,321890976,684972288,0,228324096,228324096,684972288,684972288];
const cap=base.slice();
let k=prem;
for(const [i,t] of y){
 const [v,u]=types[i];if(!Number.isInteger(t)||t<0||t>u)throw Error("type capacity");
 k+=t;v.forEach((n,j)=>cap[j]+=n*t);
}
if(new Set(y.map(t=>t[0])).size!==y.length)throw Error("type repetition");
if(k*2002!==650831*Q||x.reduce((s,v)=>s+v,0)!==888*Q||x[A.indexOf(584)]!==72*Q)throw Error("bank totals");
if(x.some((v,j)=>v<0||v>cap[j]||!Number.isInteger(v)))throw Error("mask stock");
for(let v=1;v<1024;v++)if(x.reduce((s,n,j)=>s+n*dot(v,A[j]),0)<192*Q)throw Error("cut "+v);
const j=A.indexOf(9);if(types.some(([v,u])=>v[j]&&u>0)||91*(Q*X[j]-base[j])!==15*Q)throw Error("fixed-vector obstruction");

const fixed=inv(true), yf=[[207,127457352],[208,29272320],[209,11753280],[218,366960],[219,600600],[220,600600],[223,120120],[228,240240],[234,240240],[237,360360],[238,360360],[247,480480],[250,720720],[251,720720],[253,720720],[266,720720],[271,720720],[272,720720],[276,1441440],[278,1441440],[281,1441440],[284,2882880],[285,1441440],[299,2882880],[314,343200],[315,686400],[319,102960],[320,102960],[321,1372800],[322,137280],[325,205920],[326,205920],[327,205920],[335,205920],[336,205920],[338,274560],[339,1552320],[340,411840],[342,1235520],[343,617760],[344,411840],[345,617760],[347,2471040],[348,823680],[352,3397680],[355,4530240],[361,6795360],[373,13590720],[374,13970880],[375,3516480],[376,4656960],[377,411840],[395,76108032],[396,6209280],[397,3104640],[404,28856256],[422,950400],[423,1900800],[428,1900800],[432,3801600],[433,380160],[436,3801600],[439,570240],[440,570240],[442,570240],[449,5702400],[450,185099904],[451,9266400],[452,9266400],[453,7603200],[454,760320],[456,1853280],[463,5559840],[464,2779920],[465,1853280],[466,2779920],[469,24710400],[470,11119680],[471,3706560],[485,78008832],[486,1140480],[487,1140480],[502,43908480],[507,1782000],[508,1782000],[513,356400],[516,6652800],[519,387858240],[520,43110144],[521,28740096],[522,28740096],[523,14370048],[527,56795904],[528,47900160],[530,28512000],[532,19160064],[565,100324224],[576,293559552],[577,48926592],[585,109343520],[586,81544320],[587,8236800],[599,17297280],[606,34594560],[611,34594560],[614,69189120],[636,24216192]];
const cf=fixed.base.slice();
let kf=fixed.prem;
if(new Set(yf.map(t=>t[0])).size!==yf.length)throw Error("fixed type repetition");
for(const [i,t] of yf){
 const [v,u]=fixed.types[i];if(!Number.isInteger(t)||t<0||t>u)throw Error("fixed type capacity");
 kf+=t;v.forEach((n,j)=>cf[j]+=n*t);
}
if(kf*2002!==650996*Q||X.some((n,j)=>n*Q>cf[j]))throw Error("fixed optimum");

```
