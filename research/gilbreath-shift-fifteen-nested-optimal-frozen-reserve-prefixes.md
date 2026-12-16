# The two frozen shift-15 winners admit nested optimal reserve banks

The [242/400 class](https://github.com/eliottcassidy2000/math/blob/3ac1d67c54ae51b88cc47e75934b96db66c1c696/research/gilbreath-shift-fifteen-low-reserve-242-400.md) and the [globally optimal four-loss class](https://github.com/eliottcassidy2000/math/blob/6b2f372286dbd119ca8ed0e1b1e9a786faee37be/research/gilbreath-shift-fifteen-560-reserves-with-zero-flags.md) both have a stronger property: for each fixed base, all minimum reserve banks can be attained by prefixes of one assigned prime sequence. Raising the fault tolerance never moves any previously assigned residue. Each prefix uses the minimum number of primes and the least possible largest prime for that class. No flag reports are needed.

| Actual bucket losses tolerated | 242/400 base: reserves / cap | 560 base: reserves / cap |
|---:|---:|---:|
| 1 | 103 / 743 | 105 / 757 |
| 2 | 242 / 1741 | 244 / 1753 |
| 3 | 400 / 2971 | 400 / 2971 |
| 4 | 561 / 4297 | 560 / 4289 |

For any class, start with the sum of positive deficits to the threshold and subtract at most one per double-hit reserve prime. There are only ten potential double-hit primes since the span in half-offsets is 170. The 242/400 class preassigns all ten to pairs of distinct single-contact sites. That simultaneously spends their full two-incidence saving for every threshold from two contacts upward.

The 560 class has a different transition. Prime 167 cannot protect two *currently* deficient sites when preparing for one loss. Nonetheless assign it immediately to the pair of half-offsets (2,169). They start with one and two contacts respectively. The first contact at 2 is needed now, and the extra contact at 169 becomes useful when raising the threshold from two to three. Select all nine other paired assignments on disjoint one-contact sites, avoiding site 2. This spends exactly nine savings at the first threshold and all ten from the second threshold onward, without relocating prime 167. The other primes exceed the full span and are assigned in increasing order as fresh singletons.

These are nested optima **within each frozen class**. They do not claim the first two columns of budgets are globally optimal across all starts at fewer than four losses, and they certify no prime endpoints.

```js
const Mark=[0,15,32,54,77,92,125,140,155,170],X=Array.from({length:169},(_,i)=>i+1).filter(x=>!Mark.includes(x));
const prime=p=>p>=2&&Array.from({length:Math.max(0,Math.floor(Math.sqrt(p))-1)},(_,i)=>i+2).every(a=>p%a);
const P=Array.from({length:107},(_,i)=>i+3).filter(prime);
const S=["2237808751985868190199316871885288993795783","37846977621435670896899919800050442513621023"];
const seed=[
 [[113,3],[127,17],[131,18],[137,21],[139,20],[149,14],[151,9],[157,8],[163,5],[167,2]],
 [[113,18],[127,20],[131,17],[137,12],[139,14],[149,9],[151,8],[157,3],[163,5],[167,2]]
];
const expected=[[103,242,400,561],[105,244,400,560]], caps=[[743,1741,2971,4297],[757,1753,2971,4289]];
const legal=(p,x)=>Mark.every(y=>(x-y)%p!==0);
for(let j=0;j<2;j++){
 const s=BigInt(S[j]),D=X.map(x=>P.filter(p=>(s+2n*BigInt(x))%BigInt(p)===0n).length);
 if(s%2n!==1n||Mark.some(x=>P.some(p=>(s+2n*BigInt(x))%BigInt(p)===0n))||D.some(d=>!d))throw Error("base");
 const B=seed[j].slice(), C=D.slice();
 for(const [p,x] of B){
  if(!prime(p)||!legal(p,x)||X.filter(y=>(x-y)%p===0).length!==2)throw Error("double");
  for(let i=0;i<X.length;i++)if((X[i]-x)%p===0)C[i]++;
 }
 if(j===1&&X.some(x=>D[X.indexOf(x)]===1&&X.some(y=>y>x&&(x-y)%167===0&&D[X.indexOf(y)]===1)&&legal(167,x)))throw Error("167 lower");
 let p=170;
 for(let r=1;r<=6;r++){
  for(let i=0;i<X.length;i++)while(C[i]<r+1){do{p++;}while(!prime(p));if(!legal(p,X[i]))throw Error("singleton");B.push([p,X[i]]);C[i]++;}
  const demand=D.reduce((s,n)=>s+Math.max(0,r+1-n),0);
  const low=demand-(j===1&&r===1?9:10);
  if(B.length!==low||new Set(B.map(e=>e[0])).size!==low||C.some(x=>x<r+1))throw Error("nested optimum");
  if(r<=4&&(B.length!==expected[j][r-1]||B.at(-1)[0]!==caps[j][r-1]))throw Error("table");
  if(r>4&&B.length!==161*r-(j===0?83:84))throw Error("tail");
 }
}

```
