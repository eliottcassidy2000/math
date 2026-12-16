# A better shared Pell seed puts both Collatz squares near the product floor

Starting from the [shared conic construction](https://github.com/eliottcassidy2000/math/blob/67261cf11037f9fd20da767ceb590b399cbd948f/research/collatz-quarter-phase-synchronized-fourteen-original-rails-shared-conic.md) and the [fixed-ratio center crop](https://github.com/eliottcassidy2000/math/blob/f0ef0c49b4c9d0c6c2d6182ee29e8548cf366ec5/research/collatz-original-quarter-phase-pell-inherited-factor-crop.md), change the common seed from T=1 to **T=276**, namely v₀=1,695,745. Along one infinite shared Pell subsequence both original rails now fit in squares whose common radius divided by v tends to
```
84960/41 = 2072.1951219512…
```
Both have fourteen distinct physical products and distance three over the twenty named tables. The radius is just **0.1402%** above the unavoidable phase-8064 product floor sqrt(2124·2016)=2069.2955323… for this exact menu. This is neither an optimality claim over all factorizations or menus nor a Collatz descent statement.

## How the common seed improves the crop

Keep all products from the original synchronized construction. The two exceptional seed products factor as
```
plus:  3212295392 × 2636212036
minus: 2923798025 × 2896329718
```
Assign the first factor to the minus square-root branch in both cases. In the notation of that construction, the two normalized quadratics at v₀ again give the same Q(x)=αx²+βx, with α positive nonsquare and β positive. The four limiting normalized exceptional coordinates are strictly positive and strictly below the displayed cap. An integral Pell orbit, taken in a single sufficiently small congruence class by powering the norm-one unit, preserves v≡v₀ modulo every desired fixed modulus as well as the two exceptional factorizations. Therefore one also preserves *all* center ratio choices simultaneously. The products themselves never change.

Specifically at phase y divisible by four take q=y/4 and split qv(2124v+k) as
```
(2124v+k)·r/s   times   qv·s/r.
```
The table in the replay lists (r,s) per phase per rail, with s|2124v₀+k and r|qv₀. Preserve those divisions on the common suborbit. The plus phase 8064 with (r,s)=(40,41) has first-factor limit 2124·40/41, exactly the stated cap; the matching minus phase fits with (109920,112961). Every chosen factor ratio and the exception limits are checked by integer comparisons only. Factor positivity, nonsquare discriminant, divisibility, all distinct physical products, and all 190 distances on both rails are checked independently of the seed search's floating-point ranking.

In any square containing the same y=8064 product, its larger factor is at least its square root. Hence its limiting normalized radius is at least sqrt(2124·2016); this comparison is independent of the way the other phases are realized.

## Replay

```js


const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
const F=(n,d=1n)=>{if(d===0n)throw Error("zero");if(d<0n){n=-n;d=-d;}const g=gcd(n,d);return [n/g,d/g];};
const add=([a,b],[c,d])=>F(a*d+b*c,b*d),neg=([a,b])=>[-a,b],sub=(a,b)=>add(a,neg(b)),mul=([a,b],[c,d])=>F(a*c,b*d),div=([a,b],[c,d])=>F(a*d,b*c);
const gt=([a,b],[c,d])=>a*d>b*c;
const sqrt=n=>{let a=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){let b=(a+n/a)>>1n;if(b>=a)return a;a=b;}};
const ell=2124n,v0=1695745n,y=5546n;
const data=[[2791n,-222n,3212295392n,2636212036n],[-895n,-650n,2923798025n,2896329718n]];
const cs=data.map(([k,d,a,b])=>{const f=y*(ell*v0+k)*v0+d;if(f!==4n*a*b)throw Error("seed");return [F(y*(2n*ell*v0+k),f),F(y*ell,f)];});
const [[u,p],[z,q]]=cs, dif=div(sub(u,z),F(2n)),s=div(sub(p,q),dif);
const b1=div(add(s,dif),F(2n)),b2=div(sub(s,dif),F(2n));
const alpha=sub(mul(b1,b1),p),beta=sub(mul(F(2n),b1),u);
if(sub(mul(b2,b2),q).join()!==alpha.join()||sub(mul(F(2n),b2),z).join()!==beta.join())throw Error("shared");
if(!gt(alpha,F(0n))||!gt(beta,F(0n)))throw Error("positivity");
if(sqrt(alpha[0])**2n===alpha[0]&&sqrt(alpha[1])**2n===alpha[1])throw Error("square");
const C=F(84960n,41n);
const ratio=[[[2624,"1695745","3029239"],[7544,"1145","1189"],[7708,"1145","1189"],[5704,"105136190","124198799"],[5828,"79700015","87847931"],[7316,"1145","1189"],[3612,"21","29"],[6192,"36","41"],[7224,"1145","1189"],[8064,"40","41"],[7488,"39","41"],[6136,"26","29"],[7176,"117006405","124198799"]],[[2624,"11848","21371"],[7544,"60721","64681"],[7708,"15940003","16752379"],[5704,"52670","64681"],[5828,"45911","55685"],[7316,"418841","452767"],[3612,"229","355"],[6192,"2034894","2393197"],[7224,"458","497"],[8064,"109920","112961"],[7488,"1356596","1449401"],[6136,"27022","31885"],[7176,"1328457","1449401"]]];
for(let i=0;i<2;i++){
 const [k,_,a,b]=data[i],c=[b1,b2][i],U=ell*v0+k;
 if(!gt(c,F(0n))||!gt(mul(c,c),alpha))throw Error("lower factor");
 // a multiplies c−sqrt(alpha); b multiplies c+sqrt(alpha).
 const gapMinus=sub(c,div(C,F(a))),gapPlus=sub(div(C,F(b)),c);
 if(gt(gapMinus,F(0n))&&!gt(alpha,mul(gapMinus,gapMinus)))throw Error("minus factor cap");
 if(!gt(gapPlus,F(0n))||!gt(mul(gapPlus,gapPlus),alpha))throw Error("plus factor cap");
 for(const [y,rs,ss] of ratio[i]){
  const r=BigInt(rs),s=BigInt(ss),q=BigInt(y)/4n;
  if(U%s||(q*v0)%r)throw Error("bad seed divisibility");
  if(gt(F(ell*r,s),C)||gt(F(q*s,r),C))throw Error("center cap");
 }
}
if(F(ell*40n,41n).join()!==C.join())throw Error("binding");
const phases=[5546n,2624n,7544n,7708n,5704n,5828n,7316n,3612n,6192n,7224n,8064n,7488n,6136n,7176n];
const coeff=[164n,184n,84n,124n,94n,144n,104n,129n,59n,64n];
const mod=(a,b)=>(a%b+b)%b;
for(let s=0;s<2;s++){
 const [k,delta,a,b]=data[s],j=k+ell,r=s===0?297n:1227n;
 const N=(ell*v0+k)*v0, d=coeff.map(c=>mod(c*j-4n*r,6144n));
 const m=coeff.map((c,i)=>(c*N-d[i])/4n);
 if(phases.slice(1).some(y=>y%4n||y/4n>ell))throw Error("center coordinate");
 const p=[a*b,...phases.slice(1).map(y=>y*N/4n)];
 if(new Set(p).size!==14)throw Error("owner collision at seed");
 const tables=Array.from({length:20},(_,i)=>phases.map((y,l)=>{
   const I=i%10,t=y/coeff[I],off=l===0?delta:0n;
   const f=t-BigInt(y%coeff[I]===0n&&off<t*((i>=10?48n:0n)-d[I]));
   if(f!==p[l]/(m[I]+(i>=10?12n:0n)))throw Error("eventual word");
   return Number(f&1n);
 }));
 let D=14;
 for(let i=0;i<20;i++)for(let j=0;j<i;j++)D=Math.min(D,tables[i].reduce((z,b,k)=>z+(b^tables[j][k]),0));
 if(D!==3)throw Error("distance");
}


```
