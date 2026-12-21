# Two-sided enclosure of the Collatz small-wall dyadic modulation

The [small-wall leading escape law](https://github.com/eliottcassidy2000/math/blob/4ec407880b08e23d338bed1dac67ec9633d62724/research/riemann-collatz-small-intercept-leading-escape-law.md) identifies the normalized continuous escape coefficient along a dyadic ray with F(u)/(2u), where F is the stationary CDF of the fair affine chain x↦x/2 or x↦(3x+1)/2, and 1/2≤u≤1. The [signed expansion certificate](https://github.com/eliottcassidy2000/abstract-structures/blob/c43f4d7f105b15d727fab210375e10086270105c/abstract-concepts/collatz-dyadic-escape-profile-quantified-oscillation.md) shows at least a 1.2% spread. A complementary direct CDF enclosure gives the following genuinely two-sided bound:
```
1.0257 < sup[F(u)/u] / inf[F(u)/u] < 1.0283.
```
In particular, the largest leading coefficient is between 2.57% and 2.83% above the smallest. This is a statement about the continuous envelope, not a bound on integer Collatz trajectories.

## Enclose the unbounded stationary law before rounding the phase

Stationarity gives the exact scalar identity
```
F(x) = (F(2x)+F((2x−1)/3))/2.
```
At nonpositive arguments use zero: the stationary law is positive almost surely, since almost every past coefficient string contains an odd update with positive affine charge. For 0<x<2⁻²², doubling within the small-height identity gives F(x)≤2x≤2⁻²¹. At x≥2⁴⁰ use
```
1−2⁻¹⁶ ≤ F(x) ≤ 1.
```
Indeed the stationary perpetuity has E√X≤(√(1/2)/2)/(1−ρ(1/2))<11, by applying subadditivity of square root to its nonnegative series and summing the mean square-root products. Here ρ(1/2)=(1+√3)/(2√2)<0.967. Markov gives 1−F(x)≤11·2⁻²⁰<2⁻¹⁶. Thus neither end of the lookup is a fictitious boundary condition.

Between those boundaries, keep 4,096 dyadic points per octave. For each of the two backward arguments of the CDF identity, round its evaluation point downward for the lower table and upward for the upper table, using monotonicity of the *true* CDF. Average with outward rounding at integer scale 2⁴⁰. Starting from 0 and 1 everywhere gives valid enclosures at every finite iteration. There is no convergence claim needed for acceptance, and no sampled-path frequencies are used.

At iteration 650 the two marked intervals, in units 2⁻⁴⁰, are
```
F(3/4)      : [239643738152, 239746014771]
F(127/128)  : [308973795846, 309084957808]
```
Their opposite endpoints give the lower ratio. To enclose the global ratio above, on each dyadic phase interval [u,v] in [1/2,1], use F(u)/v below and F(v)/u above. Across all 4,096 intervals the replay gives 0.2827997 ≤ F(x)/x ≤ 0.2907962. This yields the stated upper bound by a final integer comparison. The endpoints and selected phase inputs are all exact dyadic points.

All the grid-point comparisons and outward rounding operations are exact in ordinary binary64: the grid has 12 fraction bits per octave, both inverse-argument numerators are dyadic, the /3 comparison is made by multiplying the grid point by 3, and the only rounded arithmetic on the stored values is averaging integers no larger than 2⁴⁰. The final cross-products in the proof use BigInt.

```js
const D=4096,S=2**40,vals=[];
for(let k=-22;k<=40;k++)for(let j=D;j<2*D;j++){let x=j/D*2**k;if(x<2**40)vals.push(x);}
const N=vals.length;
function child(n,d){
 if(n<=0)return [-2,-2];
 if(n>=d*2**40)return [N,N];
 let l=-1,h=N;while(h-l>1){let j=(l+h)>>1;if(d*vals[j]<=n)l=j;else h=j;}
 return [l,l>=0&&d*vals[l]===n?l:h];
}
let a=new Int32Array(N),b=a.slice(),c=a.slice(),d=a.slice();
for(let i=0;i<N;i++){[a[i],b[i]]=child(2*vals[i],1);[c[i],d[i]]=child(2*vals[i]-1,3);}
let L=new Float64Array(N),U=new Float64Array(N).fill(S),l=L.slice(),u=U.slice();
const hi=2**40-2**24,lo=2**19;
function ld(i){return i<0?0:i>=N?hi:L[i];}
function ud(i){return i===-2?0:i<0?lo:i>=N?S:U[i];}
for(let k=0;k<650;k++){
 for(let i=0;i<N;i++){l[i]=Math.floor((ld(a[i])+ld(c[i]))/2);u[i]=Math.ceil((ud(b[i])+ud(d[i]))/2);}
 [L,l]=[l,L];[U,u]=[u,U];
}
function box(x){const a=child(x,1);return [ld(a[0]),ud(a[1])];}
const p=box(3/4),q=box(127/128);
if(N!==253952 || p.join()!=="239643738152,239746014771" || q.join()!=="308973795846,309084957808")throw Error("phase checkpoint");
if(BigInt(p[0])*127n*10000n <= BigInt(q[1])*96n*10257n)throw Error("lower ratio");
for(let j=D;j<2*D;j++){
 const a=j/(2*D),b=(j+1)/(2*D);
 if(BigInt(box(a)[0])*BigInt(2*D)*10000000n < BigInt(j+1)*BigInt(S)*2827997n)throw Error("global lower");
 if(BigInt(box(b)[1])*BigInt(2*D)*10000000n > BigInt(j)*BigInt(S)*2907962n)throw Error("global upper");
}
if(10000n*2907962n>=10283n*2827997n)throw Error("upper ratio");
console.log({N,p,q});

```
