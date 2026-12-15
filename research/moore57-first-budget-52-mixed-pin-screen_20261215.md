# Mixed 52-pin profiles for the conditional degree-57 Moore guard

**Conditional necessary screen, not a repair.** The [51-pin second-moment obstruction](https://github.com/eliottcassidy2000/math/blob/88975d68d109d5ec117169afe0d4ded6ec16ba9e/research/moore-57-52-pin-overlap-second-moment.md) moves the open case to 52. Extend the [marked overlap adjacency and rounded projection](https://github.com/eliottcassidy2000/math/blob/6e91ca72b75c966e4bb864d888b434ebb7f57348/research/moore57-overlap-adjacency-and-integer-projected-screen_20261215.md) to mixed pins. The variance-only result was also obtained [independently](https://github.com/eliottcassidy2000/math/blob/09e19e8c3d0c7e10c55c417a074ffbbef210032e/research/heraclitus_moore57_52_pin_mixed_variance_profiles_20261215.md). The extra integral projection sharpens its ceilings.

| Moves | Unchanged pins | Survivors, range | Largest overlap, range | Passing (order, largest overlap) pairs |
|---:|---:|---:|---:|---:|
| 50 | 2 | 691–777 | 6–10 | 262 |
| 51 | 1 | 642–774 | 6–12 | 513 |
| 52 | 0 | 593–771 | 5–13 | 836 |

No budget-52 case with at least three unchanged pins survives the screen. These are numerical ranges, not assertions of realizability.

Let B=k+u, with k moves and u unchanged pins, discarding redundant unchanged pins or padding with useful ones. Set δ=57−B; m and E are the order and total internal degree of the remainder. Let c count moved neighbors, w=(c−1)_+, and D=sum w=58k+u−3250+m. At a survivor and at a vertex with w>0, every moved star deletes one neighbor before duplicates are merged, and at most u additional neighbors can be deleted. Hence d_R≥δ+Aw on both marked sets. First-moment counting, and then squaring nonnegative marks, give
```
E ≥ (57−k)m−min(57u,um)+δD+wᵀAw,
sum_R(degree−δ)^2 ≥ δ[k(k−1)−D]+wᵀAw.
```
For the second inequality use (Σ w_i)^2≥Σ w_i², then use d_R≥δ+Aw on the overlap set and w_i²w_j+w_j²w_i≥2w_iw_j on its edges. The [two-mark spectral minor](https://github.com/eliottcassidy2000/math/blob/6e91ca72b75c966e4bb864d888b434ebb7f57348/research/moore57-overlap-adjacency-and-integer-projected-screen_20261215.md), now with k movers, yields
```
wᵀAw ≥ D²/50 + 8D − 8k(k−1)
        + (50k(k−1)−kD)^2/[50k(400−k)].
```
Round this up to a nonnegative even integer. Expand P(d)=(d−j)(d−j−1) about δ to spend the mixed second moment in the [pentagon endpoint inequality](https://github.com/eliottcassidy2000/math/blob/87166b479c96505316047a2dd455b1ae567df10f/research/moore-ferrers-pentagon-occupancy-integer-degree-screen.md). For each j, the replay verifies the exact coefficient on P(d)/d+P(e)/e for every permitted edge degree pair, as in the 51-pin obstruction. The degree ceiling is floor((m−1)/(1+(δ−1)²)), by counting distinct destinations of length-three paths from one root and its first neighbors.

For the integer check, let y be the survivor indicator and project the integer vector (A+8I)y onto the constants and the centered (A+8I)x for the mover indicator x. There are no mover–survivor edges. The centered projection coefficient is −m/(400−k), so the predictions on survivors and singly covered deleted sites are respectively 8m/(400−k) and 7m/(400−k). The error budget is 15(E+8m−8m²/(400−k)). Balance the integer survivor entries at their prescribed sum E+8m; charge the nearest-integer error on at least 57k−2D singleton entries. The latter bound follows because the open star union has size 57k−D and at most D repeated vertices. This still works with unchanged pins because redundant ones are omitted.

The [rooted cap and pair-budget screens](https://github.com/eliottcassidy2000/math/blob/6c8ce42d2127b4657c0946c4255f07911281e6bf/research/moore-57-ferrers-48-to-56-pin-bound.md) and the 913-site global cap are also enforced. Cases k<2 cannot approach that cap. The calculation permits pentagons throughout and does not change either the conditional 52–56 pin interval or the separate observed-read interval.

```js
const ceil=(a,b)=>Math.ceil(a/b);
const cert=new Map();
function lam(lo,hi,j){
 const key=[lo,hi,j].join();
 if(cert.has(key))return cert.get(key);
 let R=Infinity, S=3*j*j-j,I=-2*j**3-j*j+j;
 const P=d=>(d-j)*(d-j-1);
 for(let d=lo;d<=hi;d++)for(let e=d;e<=hi;e++){
  const f=P(d)*e+P(e)*d;if(!f)continue;
  const C=2*(d-1)*(e-1)+(d<=j&&e>j?e-d:0);
  R=Math.min(R,Math.floor(((C-2*S)*d*e-I*(d+e))/f));
 }
 if(R<0)throw Error(key);cert.set(key,R);return R;
}
let result={};
for(let B=51;B<=55;B++){
 const dd=57-B,R=[],all=[];
 for(let k=2;k<=B;k++)for(let m=1;m<=913;m++){
  const u=B-k,D=58*k+u-3250+m;
  if(D<0)continue;
  let ts=[];
  for(let t=2;t<=Math.min(k,B-28);t++)if(D>=Math.max(ceil(k*(k-1),t),t*(k-t)+t-1))ts.push(t);
  if(!ts.length)continue;
  const lo=dd,hi=Math.min(57,Math.floor((m-1)/(1+(lo-1)**2)));
  if(hi<lo)continue;
  const den=50*k*(400-k), N=D*D*k*(400-k)+(8*D-8*k*(k-1))*den+(50*k*(k-1)-k*D)**2;
  const overlap=2*Math.max(0,ceil(N,2*den));
  const ee=Math.max(dd*m,2*ceil(8*m*m-8*m*(400-k),2*(400-k)),(57-k)*m-Math.min(57*u,u*m)+dd*D+overlap);
  const minE=2*ceil(ee,2);
  for(let E=minE;E<=m*hi && E*((E-m)**2+m*m)<=(m-1)*m**3;E+=2){
   const H=400-k,Z=E+8*m,r=Z%m, f=(7*m)%H, dist=Math.min(f,H-f);
   const err=(Z*H-8*m*m)**2+r*(m-r)*H*H+m*Math.max(0,57*k-2*D)*dist*dist;
   if(err>15*m*H*(Z*H-8*m*m))continue;
   let found=true;
   for(let j=lo;j<=hi;j++){
    const S=3*j*j-j,I=-2*j**3-j*j+j,h=j-lo, c=lam(lo,hi,j);
    const pen=Math.max(0,dd*(k*(k-1)-D)+overlap-(2*h+1)*(E-lo*m)+h*(h+1)*m);
    if((S+1)*E+(I+1)*m+(Number.isFinite(c)?c:0)*pen>m*m){found=false;break;}
   }
   if(found){for(let t of ts)R.push([k,m,t,E]);break;}
  }
 }
 result[B]=R;
const range=(arr,i)=>[Math.min(...arr.map(z=>z[i])),Math.max(...arr.map(z=>z[i]))];
 console.log([B,R.length,[0,1,2].map(i=>range(R,i)),B===52?[50,51,52].map(k=>{const x=R.filter(z=>z[0]===k);return [k,x.length,range(x,1),range(x,2)];}):null]);
}

```
