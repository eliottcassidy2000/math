# The Laurent trace gate under reciprocal perturbations

The [two-pole transfer](https://github.com/eliottcassidy2000/math/blob/38617f6b98498340daa6e77a1ecda66acb267b75/research/exponential-integral-laurent-two-pole-local-trace.md) requires that the trace of a strict-window primitive across the cluster at zero be constant as a function of the target t. The [generic instability example](https://github.com/eliottcassidy2000/math/blob/9f916b97bf21f6e7eb0d15ab3e7a10f1acb47967/research/exponential-integral-two-pole-gate-gcd-and-branch-instability.md) adds x, leaving none of the nonconstant primitives of x¹²+x⁻¹². Keeping reciprocal symmetry instead gives an exact intermediate law.

## All strict-window directions for a reciprocal map

Let q(x)=P(x+x⁻¹), with P of degree d≥1. Assume P(2)≠P(−2) and P(2) is a regular value of P (including P′(2)≠0). Then in the strict Laurent window −d<j<d the primitives that pass the gate are **exactly the reciprocal-even primitives**. The nonconstant dimension is d−1.

Write y=x+x⁻¹. Near t=∞, the zero cluster takes one member of each reciprocal pair over the d roots of P(y)=t. A small loop around P(2) swaps precisely the two x-branches over y=2. Every other y-branch is regular and avoids ±2 there. The y-cover is connected and its monodromy on those d branches is transitive, so conjugating this loop gives an individual swap in each pair. Analytically continue the constant cluster trace before and after the swap; the only changed summand gives A(x)=A(1/x) on a local branch, hence identically. Conversely every reciprocal-even A in the window is Q(y) with deg Q<d. Newton sums of roots of P(y)−t of degrees strictly below d do not involve its constant coefficient, so the cluster trace is constant. In particular *all* directions surviving in this stratum vanish identically as reciprocal-endpoint integrals, not merely at one algebraic parameter.

## Add a cyclic cover and count both losses

For q(x)=P(x^g+x⁻ᵍ), with the same P hypothesis, split the primitive into powers divisible by g and powers not divisible by g. Over each inverse branch of w=x^g, summing over the g roots kills the nonmultiples, so all those pass. The multiples reduce to the preceding reciprocal gate for w. Thus within the window −gd<j<gd the nonconstant gate has dimension **2gd−d−1**. Its reciprocal-odd dimension is **gd−d**.

Take P=D_d+y, where D_0=2, D_1=y, D_(k+1)=yD_k−D_(k−1), so q=x^(gd)+x^(−gd)+x^g+x^(−g). For positive x>1 this q is strictly increasing. For algebraic b>1 the path [1/b,b] splits by reciprocity into the single monotone half [1,b] with primitive A(x)−A(1/x). Hence the odd directions give linearly independent functions of the parameter: an identically zero linear combination would give a compact real measure with all polynomial moments zero, so its odd primitive vanishes identically. Combining with the cited two-pole transfer also gives independence with 1 at each nonzero algebraic parameter within that transfer's hypotheses.

At fixed pole order gd=12 the exact dimensions are (constants omitted):
| g | d | Gate dimension | Live reciprocal-endpoint dimension |
|---:|---:|---:|---:|
| 12 | 1 | 22 | 11 |
| 6 | 2 | 21 | 10 |
| 4 | 3 | 20 | 9 |
| 3 | 4 | 19 | 8 |
| 2 | 6 | 17 | 6 |
| 1 | 12 | 11 | 0 |

For these examples, the hypotheses on P are certified by Euclid in F_1009 below. The leading coefficients of P and P′ remain nonzero mod 1009, so a constant gcd excludes any characteristic-zero common factor. Compare the [square-chord CRT pairing bit](https://github.com/eliottcassidy2000/math/blob/20f620f9b2db96d87354e7e4f7f29f682cc9d36b/research/hardy-circle-chord-crt-pairing-bit-not-carry-parity.md): a pairwise swap, not the common target label, exposes the lost coordinate. Here the swap is an actual continuation of the algebraic inverse cover. No assertion about integrals outside the gate is required.

```js
const p=1009,mod=x=>(x%p+p)%p,tr=a=>{while(a.length&&a.at(-1)===0)a.pop();return a;};
function rem(a,b){
 a=a.slice();
 while(a.length>=b.length){
  let k=a.length-b.length,v=1;
  while(mod(v*b.at(-1))!==1)++v;
  const q=mod(a.at(-1)*v);
  for(let j=0;j<b.length;j++)a[j+k]=mod(a[j+k]-q*b[j]);
  tr(a);
 }
 return a;
}
const at=(a,t)=>a.reduceRight((u,z)=>mod(u*t+z),0),D=[[2],[0,1]];
for(let d=2;d<=12;d++){
 const a=[0,...D[d-1]];
 for(let j=0;j<D[d-2].length;j++)a[j]=mod(a[j]-D[d-2][j]);
 D.push(a);
}
for(const d of [1,2,3,4,6,12]){
 let a=D[d].slice();a[1]=mod(a[1]+1);
 let b=a.slice(1).map((u,j)=>mod(u*(j+1)));
 if(at(a,2)===at(a,-2)||!b.at(-1))throw Error(d);
 a[0]=mod(a[0]-at(a,2));
 while(b.length)[a,b]=[b,rem(a,b)];
 if(a.length!==1)throw Error("repeated fiber "+d);
}
```
