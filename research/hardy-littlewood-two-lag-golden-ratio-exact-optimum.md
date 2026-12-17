# The exact two-lag optimum is golden-ratio weighting

The [optimal exponential gap for positive twin pools](https://github.com/eliottcassidy2000/abstract-structures/blob/55d00000aef37d1b7cb4645b998caa386778cf7f/abstract-concepts/hardy-littlewood-positive-pool-optimal-exponential-gap.md) and [retuned geometric construction](https://github.com/eliottcassidy2000/abstract-structures/blob/9acf275e638bc5d190265a811e81311696425a25/abstract-concepts/hardy-littlewood-geometric-pool-with-exact-inverse-norm.md) leave finite exact optimality open. At maximum lag two, the unique minimizer is a=r=(√5−1)/2 for
```
H(z)=(1+a z+(1−a)z²)^−1.
```
Its coefficient ℓ¹ norm is exactly **(2+√5)/2**. This is the sharp small-error amplification in the [positive-pool recovery theorem](https://github.com/eliottcassidy2000/math/blob/0dd84f8f342402fa89d39e96ef4e84198eb74300/research/hardy-littlewood-positive-block-pools-parity-rigidity-and-sharp-noise.md). Neither pooled prime count is estimated in this result.

## The exact value and two residue-class certificates

Write h_j for the Taylor coefficients. For 0<a<1 the series is absolutely summable, with sum 1/2 at z=1. If P_+=∑_(j≥1) max(h_j,0), then ||H||₁=3/2+2P_+. At a=r one has 1−a=r² and H=(1−rz)/(1−r³z³), so the total of the nonnegative coefficients is 1/(1−r³)=(3+√5)/4. Thus ||H||₁=2/(1−r³)−1/2=(2+√5)/2.

Let G_i be the signed sum of coefficients in residue class i modulo 3. With t=2a−1, the primitive cube-root filter gives
```
G_0 = 1/6 + 4/[3(1+3t²)],
G_1 = 1/6 − 2(1+3t)/[3(1+3t²)].
```
On [39/100,r], G_0≥1/(1−r³) with equality only at r, because |2a−1|≤2r−1 with strict inequality before r. The positive mass including h_0 is at least G_0.

On [r,71/100], positive mass including h_0 is at least G_0+G_2=1/2−G_1. The function (1+3t)/(1+3t²) increases up to t=1/3 and then decreases, since the derivative has sign 1−2t−3t². At t=2r−1 it gives 1/2−G_1=1/(1−r³); at t=21/50 the value of 1/2−G_1 is strictly larger than 1/(1−r³), by substitution. Thus the same lower bound is strict except at r on this interval too. Finally a≥82/100 forces ||H||₁≥1/2+2a>(2+√5)/2 by h_1=−a.

## Exact certificate on the two remaining intervals

On [0,39/100] and [71/100,82/100] it suffices to add the positive parts of h_1 through h_24. The recurrence h_j=−a h_(j−1)−(1−a) h_(j−2), with h_−1=0 and h_0=1, gives |h_j|≤1 and |h_j′|≤2j by induction. Their positive-part sum is therefore 600-Lipschitz. The scaled integer calculation below verifies a lower bound 13/40 on a mesh of width 1/100000. Off the mesh the sum is at least 13/40−600/100000=0.319>1/(1−r³)−1. The strict slack means no infinite-tail estimates or floating point tolerances enter the certificate. Endpoints a=0 and 1 have a parity blind mode and are not competitors.

```js
const L=100000n,N=24;
function cert(k){
 const a=BigInt(k), b=L-a;
 // H[j] = h_j L^j; sum all positive h_1,...,h_N at denominator L^N.
 let hm=0n,h=1n,S=0n,p=L**BigInt(N);
 for(let j=1;j<=N;j++){
  const v=-a*h-b*L*hm;hm=h;h=v;p/=L;
  if(h>0n)S+=h*p;
 }
 if(40n*S<=13n*L**BigInt(N))throw Error('grid '+k);
}
for(let k=0;k<=39000;k++)cert(k);
for(let k=71000;k<=82000;k++)cert(k);
```

The two methods have different roles: the residue-class sums certify the neighborhood where the exact optimum has infinitely many tail terms of alternating sign, while the rational finite-coefficient check excludes the outer ranges uniformly.
