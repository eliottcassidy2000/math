# Grade four separates the half-centered fractional and integer slab budgets

For two length-eight slabs at start separation D≥8, fix four flips in each and require grades 0–3 to match the half-full center. The exact **integer** capacity in grade four is **4D** at every D≥8 except D=12, where it is **132**. The **fractional** capacity instead grows as (4/3)D²+O(D). Thus the exact fractional quadratic and cubic budgets of the [preceding calculation](https://github.com/eliottcassidy2000/math/blob/7578e6de90b81119ce079fd04b25b5fffea18968/research/littlewood-gilbreath-separated-repair-slabs-exact-low-degree-budgets.md) stop predicting distinct-slot extremizers at grade four. This is a half-centered selection problem; [arbitrary signed swap masks](https://github.com/eliottcassidy2000/math/blob/e5c4362fc8b5957c560f25422ef846609a9f0c25/research/gilbreath-two-slab-exact-newton-repair-aperture.md) have a different normalization and a different exceptional spacing.

## Integer lock

Write a,b,c,v for the local residuals in powers one through four of t=j−7/2, against the half-full center. The first three global equations in a coordinate centered on the left slab are
```
 a_L+a_R=0
 b_L+b_R+2D a_R=0
 c_L+c_R+3D b_R+3D² a_R=0.
```
Both a and b are integers. Always |b|≤16. If D≥17, the second equation forces a_R=a_L=0. In the 70 local choices, those with a=0 have |c|≤24. Thus the third equation forces b_R=b_L=0 as well. Only {0,3,5,6} and its complement {1,2,4,7} remain. Their c residuals are −24 and +24, so the slabs must choose opposite words. Their local fourth residuals cancel, leaving ordinary global residual 4D·24 and Newton grade-four capacity 4D. The ten-slot separation checks D=8 through 16 below include the one exception, achieved by left {1,3,4,5} and right local {2,3,4,6}.

## Fractional leverage

For maximizing a fourth residual we can average the bank with its reflection across the center between slabs. This keeps both quotas and the objective, and makes the odd global residuals vanish. The surviving second equation is b=Da for the left local bank. Its ordinary fourth residual is exactly
```
 2v − 4D c + 2D² b.
```
As b≤16 and local c,v remain bounded, this gives an upper bound 32D²+O(D) before dividing by 4!. For a matching leading term, start with the left outer-quartile choice {0,1,6,7}, whose local residuals are (0,16,0,184). Mix it in proportion 1−w with {1,2,6,7}, whose residuals are (2,6,79/2,39), in proportion w=8/(D+5). This implements b=Da exactly. Use its reflection on the right. Then b→16, so the ordinary fourth residual is 32D²+O(D). The obstruction to distinct realization is not a shortage of fractional total mass: the needed first moment a=16/(D+5) is strictly between zero and one for D≥17, while the distinct bank forces a=0.

## Exact finite check

```js
const rows=[];
for(let m=0;m<256;m++){
 const A=Array.from({length:8},(_,i)=>i).filter(i=>m>>i&1);
 if(A.length!==4)continue;
 const v=Array.from({length:5},(_,k)=>Array.from({length:8},(_,i)=>2*i-7)
  .reduce((s,j,i)=>s+(A.includes(i)?1:-1)*j**k,0)/2);
 rows.push({A,v});
}
const chi=[[1],[1,1],[1,2,1],[1,3,3,1],[1,4,6,4,1]];
const local=rows.filter(x=>x.v[1]===0);
if(Math.max(...rows.map(x=>Math.abs(x.v[2])))!==64||
 Math.max(...local.map(x=>Math.abs(x.v[3])))!==192||
 String(local.filter(x=>x.v[2]===0).map(x=>x.v[3]).sort((a,b)=>a-b))!=="-192,192")throw Error("local checks");
for(let D=8;D<=16;D++){
 let best=0;
 for(const a of rows)for(const b of rows){
  const v=chi.map((row,k)=>a.v[k]+row.reduce((s,c,i)=>s+c*(2*D)**(k-i)*b.v[i],0));
  if(!v.slice(0,4).some(Boolean))best=Math.max(best,Math.abs(v[4])/384);
 }
 if(best!==(D===12?132:4*D))throw Error("finite exception");
}
```

This is the frozen model. A large degree-four budget in the joint zonotope can overprice the integer aperture by a factor growing linearly with separation, even with no forbidden slots.
