# The entire four-chart collision floor: two faces and one power-dependent interval

**Proved.** For four coupled binary charts with the same input bias b∈[0,1], the normalized collision floor of an h-fold sum, h≥1, is

    1 + 4 b^(2h) + 6 c^(2h) + 4 e^(2h) + f^(2h),

with the unique optimal pair, triple and quadruple Fourier coefficients (c,e,f) as follows.

| Bias b | Optimal coefficients |
|---|---|
| 0≤b≤1/4 | (0,0,0) |
| 1/4≤b≤7/17 | (η,−η,η), η=(4b−1)/11 |
| 7/17≤b≤2/3 | c=b−1/3+e/3, f=1−2b+2e; e is the unique real solution of g(c)+2g(e)+g(f)=0 |
| 2/3≤b≤1 | (2b−1,3b−2,4b−3) |

Here `g(x)=sgn(x)|x|^(2h−1)`. The formulas agree at their endpoints. In the middle interval the optimizer really depends on h, unlike the entire [three-chart law](nemenyi_three_chart_exact_collision_floor_20261211.md). For h=1 the scalar equation simplifies to `e=(3b−2)/13`; at b=1/2 it gives e=−1/26, versus approximately −0.06699446 at h=2. This is a finite binary projection question, not a mixed-prime CRT theorem.

## The two active constraints

Normalize collision by 16. Parseval gives a strictly convex sum of powers over nonconstant Fourier coordinates; symmetrization preserves the constraints and cannot increase it. For a symmetric candidate, the five atom numerators (16 times each individual sign-vector probability, by number of minus signs) are

    j=0: 1+4b+6c+4e+f,
    j=1: 1+2b−2e−f,
    j=2: 1−2c+f,
    j=3: 1−2b+2e−f,
    j=4: 1−4b+6c−4e+f.

The [previous onset calculation](nemenyi_three_chart_exact_collision_floor_20261211.md) gives the first two rows of the theorem. For b>7/17, first keep just j=3 and j=4 as constraints and minimize the mixed objective. Its optimum must meet both constraints at equality. Indeed if one were slack, the point would minimize with only the other half-space: otherwise move a short distance toward its single-constraint optimizer, retaining the slack inequality and improving the objective. With only j=4, convexity gives (η,−η,η), which violates j=3 in this range. With only j=3, c=0. If b≤1/2 the optimizer is all zero (and violates j=4); if b>1/2, replacing negative e or positive f by zero both improves the objective and helps satisfy j=3, so e≥0 and f≤0, which again violates j=4.

The two equalities imply c=b−1/3+e/3 and f=1−2b+2e. Differentiating `6|c|^(2h)+4|e|^(2h)+|f|^(2h)` along this line gives 4h times `g(c)+2g(e)+g(f)`. This strictly increasing function of e has a unique zero.

## The exact endpoint of that face

The dropped constraint j=2 along the line is equivalent to e≥3b−2. At e=3b−2 the derivative sign is that of

    g(2b−1)+2g(3b−2)+g(4b−3),

a strictly increasing function of b that vanishes exactly at b=2/3: there the arguments are 1/3, 0, −1/3. Thus up to 2/3 the minimizing e does satisfy j=2. The remaining j=0 and j=1 numerators along the line are 8(b+e) and 4(b−e). The root is between −b and b: at e=b all three derivative contributions are nonnegative with positive sum; at e=−b one has c=2b/3−1/3<b and f=1−4b<0, so the sum is negative. The relaxed optimum is therefore a true probability law, and is optimal on the full polytope.

## The final face even before its last coefficient becomes positive

For b≥2/3, the law with disjoint single-minus events is feasible and gives `(c₀,e₀,f₀)=(2b−1,3b−2,4b−3)`. It lies on j=2,3,4. Any feasible displacement satisfies

    Δf≥2Δc,    Δf≤2Δe,    6Δc−4Δe+Δf≥0.

In particular `0≤Δc≤Δe≤3Δc` and Δf≥0. If f₀≥0 all coefficients are nonnegative and can only increase. If f₀<0, the directional derivative of the convex objective, divided by 2h, is at least

    6g(c₀)Δc + [4g(e₀)+2g(f₀)]Δe.

If the bracket is nonnegative this is nonnegative. Otherwise use Δe≤3Δc to bound it below by `6[g(c₀)+2g(e₀)+g(f₀)]Δc≥0`, using the monotone sign computation above. Convexity proves optimality starting already at 2/3, although f₀ remains negative until 3/4. Strict convexity also proves uniqueness on the full set, not just within the symmetrized family.

The shared pattern with the three-chart calculation is to retain the highest marked read rather than force a product of marginal masses. At four charts the two missing mixed levels cannot be assigned a single scale on the whole feasible range; the h-dependent interval records the exact obstruction.

## Replay

Compare against 202,940 symmetric rational test laws and h=1,…,4, with total orbit-mass denominator up to 23. The scalar root is bracketed numerically in the replay; the proof above is exact.

```js
function optimum(b,h){
 const k=2*h-1,g=x=>Math.sign(x)*Math.abs(x)**k;
 if(b<=1/4)return [0,0,0];
 if(17*b<=7){const e=(4*b-1)/11;return [e,-e,e]}
 if(3*b>=2)return [2*b-1,3*b-2,4*b-3];
 let lo=-b,hi=b;
 for(let i=0;i<65;i++){
  const z=(lo+hi)/2;
  if(g(b-1/3+z/3)+2*g(z)+g(1-2*b+2*z)<0)lo=z;else hi=z;
 }
 const z=(lo+hi)/2;
 if(h===1&&Math.abs(z-(3*b-2)/13)>1e-12)throw Error("linear root");
 return [b-1/3+z/3,z,1-2*b+2*z];
}
const masses=(b,c,e,f)=>[1+4*b+6*c+4*e+f,1+2*b-2*e-f,1-2*c+f,1-2*b+2*e-f,1-4*b+6*c-4*e+f];
const C=[1,0,-1/3,0,1],E=[1,-1/2,0,1/2,-1],F=[1,-1,1,-1,1];
let checks=0;
for(let M=1;M<=23;M++)for(let a=0;a<=M;a++)for(let u=0;u<=M-a;u++)
 for(let v=0;v<=M-a-u;v++)for(let w=0;w<=M-a-u-v;w++){
  const z=M-a-u-v-w, m=[a,u,v,w,z], b=1-(u+2*v+3*w+4*z)/(2*M);
  if(b<0)continue;
  const [c,e,f]=[C,E,F].map(Q=>Q.reduce((s,q,i)=>s+q*m[i],0)/M);
  for(let h=1;h<=4;h++){
   const [x,y,t]=optimum(b,h), k=2*h;
   if(Math.min(...masses(b,x,y,t))< -1e-12)throw Error("feasibility");
   const score=(P,Q,R)=>6*P**k+4*Q**k+R**k;
   if(score(x,y,t)>score(c,e,f)+1e-12)throw Error([M,a,u,v,w,z,h]);
   checks++;
  }
 }
console.log({checks,halfBias:[optimum(.5,1),optimum(.5,2)]});
```
