# The many-short wheel sieve has a Farey limit below 0.345

The [circle-arc sieve](https://github.com/eliottcassidy2000/math/blob/705ee4ee37e015936e504228a1f590e0b7d99aae/research/weil-gilbreath-many-short-gaps-circle-arc-sieve.md) with sixteen shorts gave coefficient 0.349 for log B / t. Passing to the Farey limit of its **largest-gap** observable gives a coefficient **below 0.345**, using some sufficiently large but fixed number of equal shorts for all sufficiently large dyadic depths. This does not produce an observed consecutive-prime block.

## The largest-gap distribution, not the distribution of a sampled gap

Let (r_k(x)) be the measure of rotations whose first k points leave maximum circular gap at most 1/x. For Farey neighbors (a/q<a'/q') at order k, write the rotation angle as (a/q+v/(qq')), (0<v<1). The [three-gap formula of Polanco–Schultz–Zaharescu, Lemma 2.1](https://arxiv.org/abs/1511.09399) gives largest gap (v/q'+(1-v)/q): the summed gap occurs with multiplicity (q+q'-k>0). We use only its presence, not its multiplicity weighting. Put x=q/k, y=q'/k, and let T be the triangle (0<x,y≤1,x+y>1). The pairs have coprime lattice density (6/π²); each interval is weighted by (1/(qq')). Therefore
```
 r_k(ks) → F(s) = (6/π²) ∫_T [ meas{v : v/y+(1−v)/x≤1/s} / (xy) ] dx dy .
```
For completeness the coprime Riemann sum on compact parts follows by Möbius inversion and absolute convergence of (sum d^{-2}). The cusp near q≤εk contributes at most (sum_{q≤εk} q/[q(k-q)]≤ε/(1−ε)) since there are at most q possible adjacent other denominators; the other cusp is symmetric. Thus the singular weighting is controlled directly.

For s≥1/2, the region x,y≥s contributes (log² s) before the factor (6/π²). If x<s≤y, the v-length is (x(y-s)/(s(y-x))). Integrating x from 1−y to s and reflecting yields
```
 F(s) = (6/π²)[ log²(s) + ∫[s,1] 2(y−s)/(s y) · log((2y−1)/(y−s)) dy ].
```

## Transfer to the wheel coefficient

In the fixed-k sieve choose its alignment parameter α=ak with a=53/100. The coefficient bound there is (alpha/(2k)+(1/k)\int_α^k r_k(x)dx). Bounded convergence in the displayed Farey limit gives the limit
```
 a/2 + ∫[a,1] F(s) ds .
```
There is no exchange of k with the prime-wheel asymptotic: first the limit in k selects a large **fixed** k, then the earlier theorem applies at that k. The selected coefficient is <0.345 by the rational upper certificate below (it bounds the limiting expression by 0.344836125124).

Why its summations are upper bounds: F is a decreasing distribution tail, so use left endpoints in s. The inner integrand increases in y. Put w=y−s and c=2s−1; differentiation reduces monotonicity to (log(2+u)≥[u/(2+u)](1+w/s)) with (u=c/w). As (w/s≤1), the difference is at least (log(2+u)-2u/(2+u)≥log4-1>0). So right endpoints in y are valid. The code bounds (6/π²) by 0.608. Logarithms use range reduction to [1,2] and the positive atanh series with 18 terms; on this interval w≤1/3 and the omitted scaled logarithmic tail is <2 units at scale 10¹². Each computed term is rounded upward.

The [one-short wheel mean](https://github.com/eliottcassidy2000/abstract-structures/blob/cc9ca60229d5daa27c43a61ce4bb559941472660/abstract-concepts/gilbreath-one-short-shift-density-endpoint-and-wheel-mean.md) motivates the distinction between a marked coverage event and an average local weight. [Gauss's primorial construction](https://github.com/eliottcassidy2000/math/blob/091961848aef3f8af2d85500fdd1b1946d529d2f/research/gauss-gilbreath-exact-primorial-price-through-131071.md) motivates preserving the alignment cutoff, and [the orthogonal sieve](https://github.com/eliottcassidy2000/math/blob/81dc08534a2c9cd6674c37eeaf27894c13b756c1/research/lagrange-gilbreath-three-short-orthogonal-sieve-log-three-halves.md) controls the truncated tail without requiring full CRT realization.

```js
const certify=function cert(){
const S=10n**12n,N=1024n,Y=512n,D=100n*N;
const up=(a,b)=>(a+b-1n)/b;
function logSmall(a,b){const z=up(S*(a-b),a+b),sq=up(z*z,S);let v=z,res=0n;for(let j=0n;j<18n;j++){res+=up(v,2n*j+1n);v=up(v*sq,S);}return 2n*res+2n;}
const log2=logSmall(2n,1n);
function log(a,b){let h=0n;while(a>=2n*b){b*=2n;h++;}return h*log2+logSmall(a,b);}
let sum=0n;for(let i=0n;i<N;i++){
 const s=53n*N+47n*i,z=D-s;let f=up(log(D,s)**2n,S),g=0n;
 for(let j=1n;j<=Y;j++){const v=s*Y+z*j;g+=up(2n*z*j*D*log(2n*v-D*Y,z*j),s*v);}
 f+=up(g*z,D*Y);
 sum+=f;
}
const coef=53n*S/200n+up(sum*47n*608n,D*1000n);return [coef.toString(),coef<345n*S/1000n];
};
if(String(certify())!=="344836125124,true")throw Error("Farey bound");
```
