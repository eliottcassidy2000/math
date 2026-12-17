# An exact budget threshold for the closest-to-square Mondrian aspect

This concerns the known 24-piece affine layout, not all tiling patterns. [Ramanujan's gap proof](https://github.com/eliottcassidy2000/math/commit/f6616f9bb81cbb66e5ea6cbe0d92ad6d4eacec7b) finds the absolute side difference 24. Optimizing *relative* aspect under a scale-product cap X is a different question: a larger absolute gap might win at a bigger scale.

**Exact threshold.** For every integer X≥43,225, the best nonsquare aspect is attained by a board of absolute side gap 24. Choose the largest n with n(n+1)≤184800X in the progressions
```
n = 89375 + 184800 k  or  95424 + 184800 k,   k≥0.
```
The optimal aspect ratio is (n+1)/n. The threshold is sharp: the first gap-24 board needs product 43,225 (scales 133,325). Other larger-gap copies can tie at finite caps, so the result is stated as attainment. The square canvas is excluded.

The primitive sides are 24·672 and 24·275. After dividing actual sides by 24, write n for the smaller and d for their difference. Then n(n+d)=184800ab and aspect excess=d/n. The Bézout solutions at d=1 are the displayed progressions. None of the [263 forbidden reduced ratios](https://github.com/eliottcassidy2000/math/blob/09891f3b7ad2b136ef46abb9dcd4445f48e09ff7/research/heraclitus_mondrian24_complete_affine_spectrum.md) satisfies |672a−275b|=1. These solutions are already primitive since any common divisor divides 1.

Every d≥2 has excess greater than 2/sqrt(184800X). Starting with n=274175, the consecutive gap-one values are spaced by at most 178751. If n is the current incumbent and n' is the next, then sqrt(184800X)<sqrt(n'(n'+1))<n'+1≤n+178752<2n. Therefore no d≥2 beats or ties the incumbent from budget 406,776 on.

For the remaining interval it is enough to test scales no worse than (1,2), an available nonsquare board with excess 122/550. That comparison implies 220b≤672a≤330b, as follows by comparing both ratios of the sides to 672/550. The finite replay below checks all such candidates and forbids any strict improvement by d≥2 after the first gap-one board fits. The three records starting there are (product, shorter side divided by 24, a,b)=(43225,89375,133,325), (49274,95424,142,347), and (406776,274175,408,997).

```js
const T=[[1,0,0,768,11550],[2,768,0,1280,6930],[3,2048,0,14080,630],[4,2048,630,1408,6300],[5,3456,630,12672,700],[6,3456,1330,1584,5600],[7,5040,1330,11088,800],[8,5040,2130,1848,4800],[9,6888,2130,7700,1152],[10,14588,2130,1540,5760],[11,6888,3282,5775,1536],[12,12663,3282,1925,4608],[13,6888,4818,4200,2112],[14,11088,4818,1575,5632],[15,768,6930,1920,4620],[16,2688,6930,6720,1320],[17,9408,6930,1680,5280],[18,12663,7890,3465,2560],[19,2688,8250,2688,3300],[20,5376,8250,1792,4950],[21,7168,8250,2240,3960],[22,11088,10450,5040,1760],[23,0,11550,5376,1650],[24,7168,12210,8960,990]];
const gcd=(a,b)=>b?gcd(b,a%b):a;
const key=(a,b)=>{const g=gcd(a,b);return a/g+"/"+b/g};
const P=new Set([key(275,672)]);
for(const [i,,,w] of T)for(const [j,,,v] of T)if(i<=j)P.add(key(4435200,w*v));
for(const z of P){
  const [a,b]=z.split("/").map(Number);
  if(Math.abs(672*a-275*b)===1)throw Error("forbidden gap one");
}
const X=406776,cases=[];
for(let a=1;a<=X;a++)for(let b=Math.max(1,Math.floor(672*a/330));b<=Math.min(Math.floor(X/a),Math.ceil(672*a/220));b++){
  const n=Math.min(672*a,275*b),d=Math.abs(672*a-275*b);
  if(d*550<=122*n&&!P.has(key(a,b)))cases.push([a*b,d,n,a,b]);
}
cases.sort((u,v)=>u[0]-v[0]||u[1]*v[2]-v[1]*u[2]);
let best=null,records=[];
for(const z of cases){
  if(!best||z[1]*best[2]<best[1]*z[2]){
    best=z;records.push(z);
    if(z[0]>=43225&&z[1]!==1)throw Error("larger gap wins");
  }
}
if(JSON.stringify(records.filter(z=>z[0]>=43225))!=="[[43225,1,89375,133,325],[49274,1,95424,142,347],[406776,1,274175,408,997]]")throw Error("record list");
```

The gcd of the canvas sides forces the gap unit 24. That mechanism is independent of the tile count also being 24.
