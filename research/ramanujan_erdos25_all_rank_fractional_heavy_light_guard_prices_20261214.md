# Fractional guard saturation with arbitrarily many light vertices

**Proved.** For any 1≤r<k, take h≥k vertices of common weight 1, and an arbitrary finite light bank of total weight L (rescaling by the common weight is allowed). If
```
L ≤ (h−r+1)/(k−r),
```
there is a nonnegative k-row price saturating every r-guard's product demand. It uses only rows with at most r light vertices. Therefore the exact fractional bill is e_r(w)/binom(k,r). At the [candidate cap](https://github.com/eliottcassidy2000/math/blob/bc6bb5ca0b282af58510508fb434f2bc5c25f469/research/hadamard_erdos25_fractional_cap_omitted_set_obstruction_20261214.md) scale h+L=k+r−1, this covers each equal-heavy face with L≤k/(k−r+1) and h≥k, with **no bound on the number of light vertices**. For example, for triple guards on four-prime rows, four unit weights and an arbitrary light bank of total two work. This extends beyond the [seven-slot square inverse](https://github.com/eliottcassidy2000/math/blob/08b9ac6d2456dddb2d0c700984fd971f1107e4bb/research/hardy_erdos25_square_omission_guard_inverse_candidate_cap_20261214.md) but does not settle unrestricted supports with arbitrary weights or the arithmetic density in #25.

## Heavy/light triangular inverse

Write x_A=∏_{i∈A}x_i for light subset A. Let Z_A be the row price for residual set A, to be spread uniformly over its binom(h,k−|A|) heavy completions. Restrict to |A|≤r. With a=|A|, the joint guard marginal for any choice of r−a named heavy sites is equivalent to
```
Σ_{S⊇A, |S|≤r} binom(k−|S|,r−a) Z_S = binom(h,r−a) x_A .
```
There is a unique triangular solution:
```
Z_A = x_A Σ_{j=0}^{r−a} (−1)^j C_{a,j} e_j(x_outside A),
C_{a,j} = (h)_(r−a−j) (k−r) (k−r+j−1)! / (k−a)! ,
```
where (h)_d is the falling factorial. The diagonal a=r reduces to Z_A=x_A. More generally collecting a specified product x_B, B⊇A, of size a+d in the equation above gives
```
Σ_{j=0}^d (−1)^j binom(d,j) binom(k−|B|+j,r−a) C_{|B|−j,j}.
```
For d=0 this is binom(h,r−a). For d≥1 the summand after removing its alternating binomial factor and constants independent of j is (k−r+j−1)_(d−1): cancel the factorial (k−|B|+j)! first. Its d-th difference is zero. If the binomial coefficient vanishes, the same falling factorial is zero (its upper index is nonnegative), so the identity includes those boundary cases. Thus the formula gives all the exact marginals.

## Positivity with arbitrary light support

The magnitude ratio of successive coefficients is
```
C_{a,j+1}/C_{a,j} = (k−r+j)/(h−r+a+1+j).
```
Also (j+1)e_{j+1}≤L e_j. The product of these two ratio bounds is maximized at j=0, since (k−r+j)/(j+1) is nonincreasing and the remaining denominator increases. Therefore every successive term in the alternating series is no larger than its predecessor under the stated bound. Pair adjacent terms to get Z_A≥0. The per-A condition with the actual outside mass is slightly stronger: it suffices that Σ_{i∉A} x_i≤(h−r+a+1)/(k−r), and only for those A for which the alternating sum needs the bound. Below the global threshold all Z_A on positive light sets of size ≤r are strictly positive, including the empty set.

**Open families of genuinely unequal heavy weights.** For n≥k+r, the incidence columns of allowed rows (light size ≤r) span all r-guard demands, not just the symmetric subspace. Given any r-guard, extend it to k+r vertices with at most r light vertices, possible since h≥k and n≥k+r. The full square inclusion matrix on that set is invertible by the [square inverse](https://github.com/eliottcassidy2000/math/blob/08b9ac6d2456dddb2d0c700984fd971f1107e4bb/research/hardy_erdos25_square_omission_guard_inverse_candidate_cap_20261214.md) (also a special case of [Gottlieb's rank theorem](https://www.math.purdue.edu/~gottlieb/Bibliography/Incidence.pdf#page=2)). A dual vector annihilating every allowed row restricts to zero on its r-guards, hence is zero everywhere. At a strictly positive solution, right-inverting small perturbations of the entire marginal vector keeps all allowed row prices nonnegative. Consequently this family contains an open neighborhood allowing the heavy weights to be distinct, including suitable actual reciprocal-prime ratios via the prime number theorem. At the explicit four-heavy, total-two boundary (k,r,h)=(4,3,4), positivity is strict for positive lights too: the only possibly equal first pair is at A empty, where e₂>0 and the e₂/e₃ pair is strictly positive by the ratio inequality.

If a formula price is negative, this rules out a nonnegative decomposition using only ≤r light slots (symmetrize over the heavy vertices first); it does not rule out using larger light subsets. The [five-row sharp pair-cap proof](https://github.com/eliottcassidy2000/math/commit/9c6fe1b7cbc3fb07d5f604c912b2d2d56c18e752) handles additional box faces by allowing other residual subset sizes. The next test for triple guards at cap 1/6 is whether an explicit dual reduction can force enough nearly saturated weights, or whether an eight-slot profile outside this open family supplies a new obstruction. No universal sufficiency at 1/6 is asserted.

## Exact replay

The replay computes integer-scaled prices and verifies 21,126 aggregated marginals on 539 rational packets, 468 with positive support larger than k+r.

```js
let packets=0,marginals=0,big=0,seed=2107;
function rand(n){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return (seed>>>9)%n;}
const F=n=>{let z=1n;for(let a=2;a<=n;a++)z*=BigInt(a);return z};
const C=(n,t)=>t<0||t>n?0n:F(n)/(F(t)*F(n-t));
const pop=i=>{let z=0;for(;i;i&=i-1)z++;return z;};
for(let k=2;k<=7;k++)for(let r=1;r<k;r++)for(let h=k;h<=k+r;h++)for(let rep=0;rep<7;rep++){
 const q=12, n=2+rep, M=1<<n, x=Array(n).fill(0), L=Math.floor(q*(h-r+1)/(k-r));
 for(let t=0;t<L;t++){
  if(t===L-1&&rep%2)break;
  const a=rand(n);if(x[a]<q)x[a]++;
 }
 const Q=BigInt(q), prod=Array(M).fill(1n);
 for(let a=1;a<M;a++){let b=a&-a;prod[a]=prod[a^b]*BigInt(x[31-Math.clz32(b)]);}
 const den=F(k)*Q**BigInt(r), price=Array(M).fill(0n);
 for(let A=0;A<M;A++){
  const a=pop(A);if(a>r)continue;let comp=(M-1)^A;
  for(let B=comp;;B=(B-1)&comp){
   const j=pop(B);
   if(j<=r-a){
    const D=F(h)/F(h-r+a+j)*BigInt(k-r)*F(k-r+j-1);
    price[A]+= ((j%2===0)?1n:-1n)*D*(F(k)/F(k-a))*prod[A|B]*Q**BigInt(r-a-j);
   }
   if(!B)break;
  }
  if(price[A]<0n)throw Error(JSON.stringify({k,r,h,x,A}));
 }
 for(let A=0;A<M;A++){
  const a=pop(A);if(a>r)continue;let s=0n;
  for(let B=0;B<M;B++)if((B&A)===A&&pop(B)<=r)s+=C(k-pop(B),r-a)*price[B];
  if(s!==C(h,r-a)*prod[A]*(den/Q**BigInt(a)))throw Error('marginal');marginals++;
 }
 if(h+x.filter(y=>y>0).length>k+r)big++;
 packets++;
}
console.log({packets,marginals,big});
```
