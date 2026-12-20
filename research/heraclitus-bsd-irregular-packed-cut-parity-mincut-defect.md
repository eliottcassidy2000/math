# Irregular packed anchor cuts: the first defect is two parity min-cuts

[Erdős's irregular-line extension](https://github.com/eliottcassidy2000/math/blob/9a67ce2938e283e1786a6f316a3ad6351d8e8811/research/erdos-bsd-equally-spaced-packed-cut-alternation-and-first-defect.md#irregular-line-extension-the-ground-state-only-needs-order) writes the normalized packed-cut energy, up to an additive constant, as
```
E = (1/2) Σ_(1≤a<b≤n) θ_ab (P_b−P_(a−1))²,
P_j=Σ_(i≤j) σ_i,  σ_i∈{−1,1}, P_0=0,
```
where the mixed differences θ are positive for the ordered equal-occupancy, equal-slack line model. The same argument works whenever these coefficients are positive, including the cases furnished by [the equal-displacement-mass extension](https://github.com/eliottcassidy2000/math/blob/baff7e2688e392eb01f4b5d25800217ef3d87d94/research/nemenyi-bsd-equal-charge-irregular-packed-cut-alternation.md). Assume the fields are zero for the first result.

## Exact second score

For each parity r=0,1, form a graph on prefix indices j≡r mod 2, with edge (i,j) of weight θ_(i+1,j) for i<j. If there is only one vertex, omit that graph. Let γ be the smaller of the two minimum nontrivial cut weights. For n≥2 the exact first score above alternation is E_alt+2γ.

All odd-length intervals already have smallest squared difference 1 on alternation, and all even ones have smallest squared difference 0. In any nonalternating word at least one parity track of the prefixes takes two different values. Any threshold separating different values cuts that track. Each crossing edge is an even-length interval with prefix difference of magnitude at least 2, so its excess contributes at least twice its edge weight. This gives the lower bound. Conversely, assign to one side of a minimizing cut prefix value 0, to the other value 2, and set the opposite track to 1. If the cut is on the odd track instead, use −1 and 1 there and fix the even track to 0. Choose the 0 side to contain P_0 when needed. Consecutive prefix values now differ by ±1, every odd-length interval still has difference of magnitude 1, and exactly the crossing even intervals contribute 2 times weight. This constructs the second score.

Under strict positivity, every second-score word is of that form up to changing signs: both tracks nonconstant would each incur a positive cut cost of at least 2γ; with one nonconstant track and the other fixed, adjacent prefix differences already force the two-valued form. For example, singleton blocks of slack 1 at low origins 0,41,76,78,111,131,139 have unique second-score phase up to sign `-++--+-`. It has **two** equal-neighbor joins. The homogeneous one-join rule therefore does not extend to this irregular line even though alternation remains the unique ground phase up to sign.

## Arbitrary fields: a prefix lift yields a different min-cut model

In spin coordinates the direct signed pair formulation is generally not a min-cut. But with θ≥0, optimize in the prefix variables instead. Let r_j=j mod 2 and Z_j=(P_j−r_j)/2. Consecutive Z values differ by an integer in [−1,0] at an even→odd step, and [0,1] at an odd→even step, so these interval constraints plus Z_0=0 enforce exactly the original sign paths. A field Σ h_i σ_i is unary in the prefixes by telescoping.

On the finite bounds −n≤Z_j≤n use monotone bits B_(j,k)=1[Z_j≥k]. A difference constraint Z_v≤Z_u+c means B_(v,k)⇒B_(u,k−c) for all levels, with out-of-range values pinned. Monotonicity and these implications are infinite-capacity directed edges (or use capacity larger than the sum of finite capacities). Each square interval term contributes a unary cost in each endpoint and mixed term −4θ Z_i Z_j. Expanding the two threshold sums, each mixed binary cost is −4θ ab=2θ|a−b|−2θ(a+b). It is therefore a finite cut edge plus unary adjustments. This gives a polynomial-size ordinary minimum cut in a lifted graph even with arbitrary fields: O(n²) vertices and O(n⁴) edges. It does not contradict the frustration of the direct spin graph; the prefix path constraints and the additional threshold vertices matter. To find the best nonalternating score with fields one can force one equal-neighbor join of either sign, equivalently Z_(j+1)−Z_(j−1)=±1, and minimize across those 2(n−1) constrained cuts. The formula with two smaller graphs is the zero-field simplification.

This solves the ordinary interval-square packing model, not the existence of the manuscript's endpoint comparison or the original general irregular cut without a nonnegative interval decomposition. The prefix parity split is a literal use of the distinction between absolute prefix states and individual spin labels; it is not an identification with any Collatz orbit.

## Exact replay of the zero-field formula

392 deterministic irregular examples are compared with full spin enumeration. All comparisons use rational cross-ratios of the logarithmic weights, so none depend on floating point. The seven-block example additionally verifies the optimizer has two joins.

```js
(()=>{
const mul=(x,y)=>[x[0]*y[0],x[1]*y[1]],rev=x=>[x[1],x[0]],one=[1n,1n];
const cmp=(x,y)=>x[0]*y[1]>y[0]*x[1]?1:x[0]*y[1]===y[0]*x[1]?0:-1;
function calc(x){
 const n=x.length;
 const Q=(i,j)=>{if(i<0||j>=n)return one;const d=BigInt(x[j]-x[i]);return [d*d,d*d-1n]};
 const theta=(a,b)=>mul(mul(Q(a,b-1),Q(a-1,b)),rev(mul(Q(a-1,b-1),Q(a,b))));
 let gamma=null;
 for(let r=0;r<2;r++){
  const L=Array.from({length:n+1},(_,i)=>i).filter(i=>i%2===r);if(L.length<2)continue;
  for(let S=1;S<1<<(L.length-1);S++){
   let y=one;for(let i=0;i<L.length;i++)for(let j=i+1;j<L.length;j++)if((S>>i&1)!==(S>>j&1))y=mul(y,theta(L[i],L[j]));
   if(!gamma||cmp(y,gamma)<0)gamma=y;
  }
 }
 function energy(S){let y=one;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){const a=Q(i,j);y=mul(y,(S>>i&1)===(S>>j&1)?a:rev(a));}return y}
 let alt=0;for(let i=0;i<n;i+=2)alt|=1<<i;
 const b=energy(alt);let F=null,opt=[];
 for(let S=0;S<1<<(n-1);S++){
  const y=energy(S);
  if(!cmp(y,b))continue;
  if(cmp(y,b)<0)throw Error("ground");
  if(!F||cmp(y,F)<0){F=y;opt=[]}
  if(!cmp(y,F))opt.push(Array.from({length:n},(_,i)=>S>>i&1?"+":"-").join(""));
 }
 if(cmp(mul(F,rev(b)),mul(gamma,gamma)))throw Error("mincut");
 return opt;
}
let count=0;
for(let n=2;n<=8;n++)for(let i=0;i<56;i++){let x=[0];for(let a=1;a<n;a++)x.push(x.at(-1)+2+((i+7)**2 * (a+4)**3+29*a*i)%71);calc(x);count++}
const out=calc([0,41,76,78,111,131,139]);
if(out.length!==1||[...out[0]].slice(1).filter((s,i)=>s===out[0][i]).length!==2)throw Error(out);
if(count!==392)throw Error(count);
return out;
})();
```
