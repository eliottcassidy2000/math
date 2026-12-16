# The true widened center optimum has slope 650831/2002

**Proved:** on both rails, in the grouped CRT-center model at length 888D and distance 192D, the minimum number of extra centers is
```
(650831/2002) D + O(1).
```
This *attains* the [cut's rational slope](https://github.com/eliottcassidy2000/math/blob/8b1e5483ed2eef643713810c314448be37e1fcb5/research/collatz-widened-center-cut-common-rational-slope.md) in the true integer problem. It leaves open the exact finite optimum and the minimal period of its correction. The proof uses a single common limiting price-four block, compatible with the [bounded rail switch](https://github.com/eliottcassidy2000/math/blob/c5b45a4a593a5080390cb49fcd757d7238e68c48/research/collatz-widened-center-reflection-eighteen-boundary-centers.md).

## Rational inventory certificate

Use one inventory vector per center type; every occurrence of a product counts once, in its original mask. The leading endpoint/denominator sweep from the cut paper now counts the whole 30-component vector before grouping, not just its price. It yields 819 different leading inventory types outside the mandatory centers. The supplied rational primal buys every premium type (price >4) and 77 named price-four types in fixed amounts. Only nine price-four types are partially bought. The actual product inventory covers an admissible read vector x* of 888 cells per unit widening. Purchased nonzero-price product counts match x* exactly. The total additional-center weight is exactly 650831/2002. All figures are checked below with integer arithmetic after clearing the common denominator 2378376.

Let X be the published 888-cell one-width vector. Let V have +1 at masks 5, 8, 257, −1 at 1, 9, 260, and zero elsewhere. The exact primal uses x*=X+(15/91)V. Both endpoints X and X+V have distance 192, have length 888, contain 72 mandatory reads, and individually fit the full one-width stock. The replay checks all 1023 differences and each stock constraint on the endpoint vectors. Full stock equals D times the one-width stock by the [exact widening law](https://github.com/eliottcassidy2000/math/blob/cffa2bfb03418611cfd20e8b8dc066bf0c4b0cc1/research/collatz-widened-moving-root-exact-stock-dilation.md), equivalently by the two widths of each half-open shell summing to 12D times its index difference.

## Turn the rational block into a true integer bank

For each actual D and each type, the available center count is D times its rational leading density plus O(1). This follows from counting a finite set of translated reduced-denominator lattice classes between affine endpoints. Buy the mandatory centers in full. Buy the other types in the rounded-down primal proportions, clipped at actual available counts. Finitely many types, each with bounded inventory, lose only O(1) products in total. Thus the resulting inventory covers D x* except for O(1) missing products. There is no dependence of this bound on D.

Take t to be the nearest integer to 15D/91, and demand the exact read vector `(D-t)X+t(X+V)`. This vector differs from D x* by O(1), has exactly 888D entries and distance at least 192D by addition of the cut inequalities, and fits the full actual stock since both endpoints do. For each missing product choose an unused product of that mask and buy its center if needed. At most O(1) new centers are incurred. This gives a physical distinct-product bank by the same common-root grouped CRT lift as in the cut paper. The lower bound is the existing cut. Reflection transfers the result with at most 18 additional centers to the other rail while retaining every mask count. This proof does not impose a square-root crop.

In particular the [eventual periodicity theorem](https://github.com/eliottcassidy2000/math/blob/ebafc4d6d08b0d25d887a067c00698a7ab7e7e49/research/ramanujan_collatz_true_widened_center_optimum_eventual_period.md) can use the exact common coefficient above. It cannot infer that either correction equals the cut's actual periodic correction.

## Exact replay
```js
const Z=[[1,1,0],[21,11,102],[26,11,153],[27,22,51],[126,121,51],[156,121,357],[216,121,969],[336,121,2193],[16,11,51],[36,11,255]];
const prices=new Map([[3,4],[5,4],[9,2],[36,2],[48,4],[72,4],[208,4],[260,2],[386,4],[768,2]]);
const gcd=(a,b)=>b?gcd(b,a%b):a;
const cost=a=>prices.get(a)??0;

const P=2378376, A=[1,2,3,4,5,8,9,10,16,18,32,36,48,64,72,80,96,128,144,208,256,257,258,260,386,512,520,530,584,768], X=[34,24,48,0,62,14,34,24,0,0,0,96,72,0,24,0,24,24,24,72,0,14,0,34,72,0,24,24,72,72];
const priced=A.map(cost), Y=new Map([[140,20790],[146,41580],[151,41580],[152,62370],[153,62370],[160,83160],[162,124740],[164,124740],[165,124740],[171,124740],[173,124740],[174,124740],[178,249480],[181,249480],[183,249480],[184,914760],[185,914760],[186,498960],[187,1829520],[189,3659040],[190,249480],[192,45163008],[194,609840],[195,1829520],[199,2938320],[204,5488560],[205,1829520],[215,50426838],[331,85800],[337,171600],[340,171600],[344,343200],[345,34320],[351,343200],[353,51480],[354,51480],[361,514800],[366,686400],[367,68640],[368,388080],[384,1029600],[387,102960],[388,879120],[394,776160],[396,1552320],[397,3492720],[398,1164240],[401,10810800],[402,849420],[405,8198784],[406,1698840],[414,3397680],[415,1132560],[440,5997024],[478,51799176],[572,10977120],[601,97356600],[620,11975040],[621,11975040],[627,2419956],[629,11525976],[673,772200],[689,1544400],[692,1544400],[696,3088800],[701,40772160],[702,20386080],[705,4586868],[706,4586868],[711,20592000],[721,9173736],[722,12231648],[723,18347472],[724,24463296],[725,617760],[728,36694944],[815,6054048]]);
const p=x=>{x^=x>>8;x^=x>>4;x^=x>>2;x^=x>>1;return x&1;};
const exact=(a,b)=>{if(a%b)throw Error("denominator");return a/b;};
function check(T,base){
 const acc=base.slice(), full=base.slice();let count=0;
 [...T.values()].forEach(([v,s],i)=>{
  const cap=exact(s[0]*BigInt(P),s[1]),z=v.reduce((a,b,j)=>a+b*priced[j],0),k=z>4?cap:BigInt(Y.get(i)??0);
  if(k<0n||k>cap||Y.has(i)&&z!==4)throw Error("inventory");
  count+=Number(k);for(let j=0;j<30;j++){acc[j]+=k*BigInt(v[j]);full[j]+=cap*BigInt(v[j]);}
 });
 const change=A.map(a=>[5,8,257].includes(a)?1:[1,9,260].includes(a)?-1:0);
 const e=exact(15n*BigInt(P),91n);
 for(let j=0;j<30;j++){
   const target=BigInt(X[j]*P)+e*BigInt(change[j]);
   if(acc[j]<target||priced[j]&&acc[j]!==target||
    full[j]<BigInt(P*Math.max(X[j],X[j]+change[j])))throw Error("target");
 }
 for(const h of [0,1]){
  const x=X.map((v,i)=>v+h*change[i]);
  if(x.reduce((a,b)=>a+b,0)!==888||x[A.indexOf(584)]!==72||
    Math.min(...Array.from({length:1023},(_,i)=>x.reduce((s,v,j)=>s+v*p(A[j]&(i+1)),0)))!==192)
      throw Error("distance");
 }
 if(count*2002!==650831*P)throw Error("slope");
}
function leading(neg){
 const gcdB=(a,b)=>b?gcdB(b,a%b):a<0n?-a:a;
 const rat=(a,b)=>{let g=gcdB(BigInt(a),BigInt(b));return [BigInt(a)/g,BigInt(b)/g]};
 const add=(x,y)=>rat(x[0]*y[1]+y[0]*x[1],x[1]*y[1]);
 const cmp=(x,y)=>{let d=x[0]*y[1]-y[0]*x[1];return d<0n?-1:d>0n?1:0};
 const intervals=[];const divs=new Set();
 for(let i=0;i<10;i++)for(let j=1;j<=30;j++){
   const [a,b,d]=Z[i];if(j*a>=31*b)continue;
   const n=j*a*242/b;
   const l=neg?12*(a-b)-d+b:d-b;
   intervals.push({i,n,lo:rat(l,242*a),hi:rat(l+12*b,242*a)});
   for(let k=1;k*k<=n;k++)if(n%k===0){divs.add(k);divs.add(n/k)}
 }
 const phi=[...divs].map(d=>[d,Array.from({length:d},(_,k)=>gcd(k,d)===1?1:0).reduce((a,b)=>a+b,0)]);
 let bounds=[...new Map(intervals.flatMap(x=>[x.lo,x.hi]).map(t=>[t.join('/'),t])).values()].sort(cmp);

 const T=new Map(),base=A.map(()=>0n);
 for(let i=1;i<bounds.length;i++){
  const L=bounds[i-1],R=bounds[i],len=add(R,[-L[0],L[1]]),mask=new Map();
  for(const w of intervals)if(cmp(w.lo,L)<=0&&cmp(R,w.hi)<=0)mask.set(w.n,(mask.get(w.n)??0)|(1<<w.i));
  for(const [q,k] of phi){
   const v=A.map(()=>0);for(const [n,a] of mask)if(n%q===0)v[A.indexOf(a)]++;
   if(!v.some(Boolean))continue;
   const d=rat(len[0]*BigInt(k),len[1]);
   if(mask.get(4752)===584&&4752%q===0){const z=exact(d[0]*BigInt(P),d[1]);for(let j=0;j<30;j++)base[j]+=z*BigInt(v[j]);}
   else{
    const u=v.join(),z=T.get(u)??[v,rat(0,1)];
    z[1]=add(z[1],d);T.set(u,z);
   }
  }
 }
 if(T.size!==819)throw Error("inventory size");
 check(T,base);
}
leading(0);

```
