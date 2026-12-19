# A unique one-step direction repairs pinned Pollock cubes, but only eight integer examples through 900

[The one-unit singleton theorem](https://github.com/eliottcassidy2000/math/blob/16cc5a42ee232b610388d19b2aa22ee5420da546/research/shannon-pollock-unit-singleton-repairs-pinned-cube.md) makes every prime-power condition soluble on the four blocked root classes. The sign is **forced** on those classes, and local repair is not sufficient at an exact height even with repetitions allowed.

Write F(j)=(j³−j)/6; j≥2 means a positive tetrahedral number. Demand five shifted indices summing to 5m and target m³; pin one at m+d with d in {−1,0,1}. For m≡2,11,16,25 mod 27, the only locally viable choice is d≡m mod 3. Through m=900 there are 133 blocked-class roots m≥2 (132 with positive repaired singleton); exactly **eight** admit an exact positive representation with that shift. Even allowing repetitions adds no solutions in this range. There is one unordered witness at each supported root:

| m | d | Five shifted indices |
|--:|--:|:--|
| 52 | +1 | 38, 39, 53, 56, 74 |
| 65 | −1 | 40, 58, 64, 72, 91 |
| 205 | +1 | 119, 191, 206, 225, 284 |
| 259 | +1 | 146, 233, 260, 315, 341 |
| 686 | −1 | 421, 567, 685, 856, 901 |
| 835 | +1 | 392, 836, 953, 984, 1010 |
| 862 | +1 | 536, 833, 849, 863, 1229 |
| 880 | +1 | 495, 800, 881, 1055, 1169 |

The 75-seed has its original pinned representation but neither unit shift works under the same index-sum restriction. At 215 (not one of the four blocked classes), shift +1 works with 125,194,216,246,294, whereas −1 does not. Neither statement excludes other singleton shifts or unrestricted Pollock representations.

## The opposite direction fails already modulo 9 in the chart

At 3 the quartet mean A=m−d/4 is legitimate. Write its four offsets as (u+v+w, u−v−w, −u+v−w, −u−v+w)/2. Expanding the five cubes gives

    a(u²+v²+w²)+16uvw = B,
    a=4(4m−d), B=(16m³+80m−60md²−15d³)/3.

For d=0 or the sign opposite to d≡m mod 3, a is a unit. At the four listed classes, B is always divisible by 3 but not by 9 for either such d. Modulo 9, rescale each coordinate by a/16 and divide by a³/16². The image becomes exactly {0,1,2,4,5,7,8}, so nonzero multiples of 3 are missing. The right-hand residue mod 9 depends only on m mod 27. The permitted sign is locally viable by the cited theorem. At the exact integer level, the table shows both that some repairs are genuine and that many everywhere-local repairs still fail in the prescribed finite box.

## Exhaustive positive check

Sort the four free indices as a≤b≤c≤e and put Q=5m−(m+d), C=6m³+5m−(m+d)³. Once a,b are chosen, s=c+e=Q−a−b, and ce=(s³+a³+b³−C)/(3s). Thus the last pair is a quadratic reconstruction, not a heuristic search. With all four indices ≥2, the bounds a≤Q/4 and b≤(Q−a)/3 are necessary and cover every solution.

```js
function solve(m,d,distinct=true){
 const single=m+d, Q=5*m-single,C=6*m**3+5*m-single**3, out=[];
 if(single<2)return out;
 for(let a=2;a<=Q/4;a++){
  if(distinct&&a===single)continue;
  for(let b=a+Number(distinct);b<=(Q-a)/3;b++){
   if(distinct&&b===single)continue;
   const s=Q-a-b, T=s**3+a**3+b**3-C,den=3*s;
   if(T<=0||T%den)continue;
   const D=s*s-4*(T/den);if(D<0)continue;
   const x=Math.round(Math.sqrt(D));if(x*x!==D||(s-x)%2)continue;
   const c=(s-x)/2,e=(s+x)/2;
   if(c<b+Number(distinct)||(distinct&&(c===e||c===single||e===single)))continue;
   out.push([a,b,c,e,single].sort((x,y)=>x-y));
  }
 }
 return out;
}
const roots=[], image=new Set();
for(let u=0;u<9;u++)for(let v=0;v<9;v++)for(let w=0;w<9;w++)image.add((u*u+v*v+w*w+u*v*w)%9);
if(Array.from(image).sort().join()!=="0,1,2,4,5,7,8")throw Error("image");
let total=0;
for(let m=2;m<=900;m++)if([2,11,16,25].includes(m%27)){
 total++;const d=m%3===1?1:-1;
 for(const e of [0,-d]){const B=(16*m**3+80*m-60*m*e*e-15*e**3)/3;if(B%3||B%9===0)throw Error("sign");}
 const out=solve(m,d,false); if(out.length){if(out.length!==1||new Set(out[0]).size!==5)throw Error("multiplicity");roots.push(m);}
}
if(total!==133||roots.join()!=="52,65,205,259,686,835,862,880")throw Error("root census");
if(solve(75,-1,false).length||solve(75,1,false).length||solve(215,-1,false).length||
   solve(215,1,false).map(a=>a.join()).join()!=="125,194,216,246,294")throw Error("Pell controls");
```
