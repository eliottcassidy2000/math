# Conditional 52-pin Moore repairs have at most two unchanged pins

After the [51-move exclusion](https://github.com/eliottcassidy2000/math/blob/88975d68d109d5ec117169afe0d4ded6ec16ba9e/research/moore-57-52-pin-overlap-second-moment.md), extend its squared-overlap charge to **mixed** repairs at the next budget. At 52 total pins, a repair needs at least 50 moves; the exact relaxation below retains only these (move count, remainder size range) profiles:
```
50 moves, 2 unchanged: 691–779 (89 sizes)
51 moves, 1 unchanged: 642–777 (136 sizes)
52 moves, 0 unchanged: 593–774 (182 sizes)
```
These counts are numerical profiles, not realizations. They deliberately use just the pentagon test with its dispersion penalty, not the more elaborate [shifted-grid relaxations](https://github.com/eliottcassidy2000/math/blob/98c4bb57a7f0ffc358ea1938c06511ae563dcd10/research/heraclitus_moore57_pair-design_single-star_moment_cap_774_20261215.md).

Let m be moves, u=52−m unchanged, r the surviving size and q=r+u−3250+58m the overlap charge. For a survivor x let z_x be the sum of t_v−1 over its adjacent deleted open-star sites v, where t_v denotes mover multiplicity. Write u_x for its number of unchanged neighbors. Its degree is 57−m+z_x−u_x. Therefore deg(x)−5 ≥ z_x≥0, since u_x≤u. Every deleted open-star site still has at least five surviving neighbors. Just as at 51 moves, counting squares before summing gives
```
sum_x (deg(x)−5)^2 ≥ 5 [m(m−1)−q].
```
This is the mixed extension: even adversarial unchanged pins cannot make the shifted degree credit smaller than the visible nonnegative overlap term. For E=sum of surviving degrees and P_j(d)=(d−j)(d−j−1), expansion gives
```
sum P_j(deg) ≥ 5[m(m−1)−q]+(9−2j)(E−5r)+(5−j)(4−j)r.
```

For each degree bound g=min(57,floor((r−1)/17)), certify the greatest integer multiplier a_j of P_j in the [pentagon-occupancy edge inequality](https://github.com/eliottcassidy2000/math/blob/87166b479c96505316047a2dd455b1ae567df10f/research/moore-ferrers-pentagon-occupancy-integer-degree-screen.md), for thresholds j=5,…,15. The degree cap follows because a root of degree d starts at least 16d length-three paths with distinct endpoints, also excluding its d neighbors and itself. The following replay checks the edge certificate by taking the exact minimum of allowed multipliers. It combines the existing zero cut and overlap degree bounds and rooted matching obstruction. Nothing here assumes pentagons disappear.

```js
const cache=new Map;
function certificates(g){
 if(cache.has(g))return cache.get(g);
 const bank=[];
 for(let j=5;j<=15;j++){
  const S=3*j*j-j,I=-2*j**3-j*j+j; let a=999;
  for(let d=5;d<=g;d++)for(let e=d;e<=g;e++){
   const denom=(d-j)*(d-j-1)*e+(e-j)*(e-j-1)*d;
   if(!denom)continue;
   const C=2*(d-1)*(e-1)+(d<=j&&j<e?e-d:0);
   a=Math.min(a,Math.floor(((C-2*S)*d*e-I*(d+e))/denom));
  }
  bank.push([S,I,a,j]);
 }
 cache.set(g,bank);return bank;
}
const out=[];
for(let m=0;m<=52;m++){
 const u=52-m;
 for(let q=Math.max(m-1,0);q<=m*(m-1)/2;q++){
  const r=3250-58*m-u+q;
  if(r<=0||r>913)continue;
  let has=false;
  for(let t=m<2?m:2;t<=m;t++){
   if(t*q<m*(m-1)||q<t-1+t*(m-t)||(m>=2&&t===m&&q!==m-1)||
      (t>0&&56-2*(m-t)-u>=2))continue;
   has=true;break;
  }
  if(!has)continue;
  const g=Math.min(57,Math.floor((r-1)/17));
  if(g<5)continue;
  let E=Math.max(5*r,(57-m)*r+5*q-Math.min(57*u,r*u),
                  Math.ceil((8*r*r-8*r*(400-m))/(400-m)));
  E+=E%2;
  for(;E<=g*r;E+=2){
   if(E*(E-r)**2+E*r*r>(r-1)*r**3)break;
   if(certificates(g).some(([S,I,a,j])=>{
    let P=5*(m*(m-1)-q)+(9-2*j)*(E-5*r)+(5-j)*(4-j)*r;
    return (S+1)*E+(I+1)*r+a*Math.max(P,0)>r*r;
   }))continue;
   out.push([m,u,r]);break;
  }
 }
}
const profile=[...new Set(out.map(x=>x[0]))].map(m=>{
 const sizes=out.filter(x=>x[0]===m).map(x=>x[2]);
 return [m,Math.min(...sizes),Math.max(...sizes),sizes.length];
});
if(JSON.stringify(profile)!=="[[50,691,779,89],[51,642,777,136],[52,593,774,182]]")throw profile;
```

The integer products in this replay are within the exact safe-integer range of JavaScript. The conditional global pin interval remains **52–56**.
