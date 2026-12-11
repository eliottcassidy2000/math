# Sharp collision tensorization for carry-free digit banks

**Proved.** For a probability law on any finite product digit box, the minimum collision probability for the sum of h independent copies is the product of the one-digit minima, even if the digit coordinates may be arbitrarily correlated. In the binary two-sum case it is exactly `(3/8)^m`. For a uniform input on a set of binary ternary-digit words, this forces maximum ordered representation count at least `|A|²(3/8)^m`. At |A| comparable to √N with N=3^m, this is a power (N^{0.1072107…}), doubling the exponent from the [Shannon-entropy obstruction](https://app.slack.com/archives/C0CR5PHT4LR/p1797021418991529). Three- and four-digit consecutive alphabets have different, explicitly **nonuniform** optimal laws.

The result is only for carry-free digit models; it does not bound arbitrary sets of integers in Erdős #40. It applies to arbitrary real input weights, so the optimizer need not itself be the uniform law of an actual set.

## One-dimensional stationarity multiplies

Let `E_h(μ)=Σ_s (μ^{*h}(s))²` for a finite box in Z^m. Parseval writes it as the integral of `|μ̂|^(2h)` on the frequency torus. The function is strictly convex in μ: the complex norm to power 2h is strictly convex, the transform is linear, and two distinct trigonometric polynomials differ on a set of positive measure. The derivative at a given input cell x, in the ambient vector of weights, is

    ∂E_h/∂μ(x) = 2h Σ_s μ^{*h}(s) μ^{*(h−1)}(s−x),

including μ^{*0}=δ_0 when h=1. It is nonnegative. In any one coordinate, let ν_i be the minimizing probability law. Its derivative has a common value (2h E_h(ν_i)>0) on the support, by the simplex optimality condition and homogeneity; outside the support it is at least this value. At the product ν of all ν_i, the displayed derivative divided by 2h factors as the product of the corresponding one-dimensional derivatives divided by 2h. It is therefore constant on the support of ν and no smaller outside it. Convexity makes ν the unique minimizer, proving the product rule without assuming independence for competitors.

For a binary digit, reflection symmetry and strict convexity force the fair coin for every h. Its exact collision probability is `binom(2h,h)/4^h`, by squaring the binomial masses. Thus for h=2 the sharp product constant is (3/8)^m. In radix 3, two binary digits add without carry, so this is literally the sum law on integers. If r_A counts ordered representations then `Σ r_A² ≥ |A|⁴(3/8)^m` and `Σ r_A=|A|²`; their quotient lower bounds max r_A. The same argument works at h-fold carry-free radices.

## The first three explicit alphabets

For h=2 use digits 0,…,k−1 in radix 2k−1. Reflection of all symbols preserves the collision functional, so the unique one-digit optimizer is symmetric. For k=3 put `ν=(a,b,a)` and t=b/a; for k=4 use `ν=(a,b,b,a)` and the same t. Squaring the convolved masses gives

| Alphabet | One-digit objective | Positive minimizing ratio |
|---|---|---|
| 2 digits | fair coin, objective 3/8 | 1 |
| 3 digits | (6+12t²+t⁴)/(2+t)^4 | unique root of t³−3t²+6t−3=0 |
| 4 digits | (6+24t²+8t³+6t⁴)/(16(1+t)^4) | unique root of 2t³−3t²+6t−3=0 |

For the last two rows, the derivative has the sign of the indicated cubic; each is strictly increasing, negative at 0 and positive at 1, so the root is the global minimum, including the boundary case a=0 by the limit t→∞. The resulting energies are about 0.2280151943 and 0.1635012791. For a set of size at least c√N in the appropriate radix box, the maximum ordered multiplicity is at least `c² N^(1+log_(2k−1) E_2(ν))`; exponents for three and four allowed digits are approximately 0.081454 and 0.069364. In these cases using a fair alphabet would overstate the obstruction. The straight product of the optimal nonuniform one-coordinate laws is the sharp lower-energy example among weighted banks.

## Replay

Check the explicit scalar optimizers and their tensor energies, then test 2,250 weighted competitors on boxes of up to three dimensions. The optimality proof is the analytic gradient factorization; the numerical check is not used as a substitute.

```js
function e(mu,x){const R=new Map();mu.forEach((a,i)=>mu.forEach((b,j)=>R.set(x[i]+x[j],(R.get(x[i]+x[j])??0)+a*b)));return [...R.values()].reduce((s,x)=>s+x*x,0);}
function opt(k){
 if(k===2)return [.5,.5];
 let a=0,b=1;for(let i=0;i<80;i++){
  const x=(a+b)/2;if((k===3?1:2)*x**3-3*x*x+6*x-3>0)b=x;else a=x;
 }
 const t=(a+b)/2,p=1/(k===3?2+t:2*(1+t));
 return k===3?[p,t*p,p]:[p,t*p,t*p,p];
}
let s=1,checks=0;
const rnd=()=>{s=(Math.imul(s,1664525)+1013904223)>>>0;return (1+s)/4294967296};
for(let k of [2,3,4]){
 const q=opt(k),B=2*k-1,v=e(q,q.map((_,i)=>i));let x=[0],p=[1];
 for(let m=1;m<=3;m++){
  x=x.flatMap(i=>q.map((_,j)=>i*B+j));p=p.flatMap(a=>q.map(b=>a*b));
  if(Math.abs(e(p,x)-v**m)>1e-12)throw Error("product");
  for(let j=0;j<250;j++){
   const a=p.map(()=>rnd()**3),n=a.reduce((y,t)=>y+t,0);
   if(e(a.map(x=>x/n),x)<v**m-1e-12)throw Error([k,m,j]);
   checks++;
  }
 }
 console.log({k,q,v,exponent:1+Math.log(v)/Math.log(B)});
}
console.log({checks});
```
