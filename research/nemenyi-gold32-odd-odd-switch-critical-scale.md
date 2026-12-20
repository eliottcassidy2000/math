# The second Gold32 mean switch has a different activity scale

The [three-gate profile table](https://github.com/eliottcassidy2000/abstract-structures/blob/b114c6d971ead5dff7a0f37651e7dcf477b732fe/abstract-concepts/gold32-three-gate-exact-all-biased-mean-profiles.md) uses two distinct comparisons: odd versus next even, and odd versus next odd. The [odd-to-even switch](https://github.com/eliottcassidy2000/math/blob/937d3356a1c2637def38f17e708281b32369e345/research/cauchy-gold32-lazy-walk-return-threshold-ladder.md) occurs at inactivity of order log(n)/n. The odd-to-odd comparison has a separate switch at inactivity of order 1/n.

Let P_j be the return probability in j steps with probabilities q/2,1−q,q/2 on −1,0,1. For odd n tending to infinity, write a=2n(1−q). Let a_* be the strictly positive solution to
`exp(a_*)=1+2a_*`, namely 1.256431208626… .
In a fixed sufficiently small neighborhood of a_* there is a unique root a_n of P_n=P_(n+2), and
`a_n = a_* − a_*(a_*+3)/(2n) + O(n^(-2))`.
For fixed a strictly between 0 and a_*, P_(n+2)>P_n at large n. For fixed a>a_*, the inequality reverses. This is a local switch and fixed-scaled-activity result; it does not assume or claim global uniqueness of the odd-to-odd switch at each finite n. In dimensions 3k and 3k+1 the two competing profiles use n=2k−1. The direction near full activity is consistent with the [finite first-order tie breaking](https://github.com/eliottcassidy2000/math/blob/ea0bd9e49abd271fb605cccb28c29356bccc1794/research/euler-gold32-full-activity-tie-first-order.md).

## Two endpoints of the Fourier integral

Put r=2q−1=1−a/n. The spectral variable x=1−q+q cos(theta) has arcsine density `1/(pi*sqrt((1−x)(x+r)))` on [−r,1]. The difference P_n−P_(n+2) integrates x^n(1−x²). Since n is odd, write it as (I_+−r^(n+1/2) I_-)/pi with
```
I_+ = integral_0^1 y^n sqrt(1−y) (1+y)/sqrt(y+r) dy,
I_- = integral_0^1 y^n (1−ry) sqrt(1+ry)/sqrt(1−y) dy.
```
At the negative endpoint the factor 1−ry is itself of order 1/n when a is bounded, so both contributions are order n^(-3/2). Substitute z=n(1−y) and expand. After dividing both terms by sqrt(2)*Gamma(3/2)*n^(-3/2), the positive endpoint gives
`1+(a/4−9/4)/n+O(n^(-2))`;
the negative endpoint including r^(n+1/2) gives
`exp(−a)[1+2a−(a³+2a²+11a/4+9/4)/n+O(n^(-2))]`.
For the positive calculation the first-order integrand correction is (a−z)/4−z²/2 under a gamma law of shape 3/2. For the negative calculation use shape 1/2 with leading multiplier a+z, and first-order subtract
`az+(a+z)^2/4+(a+z)z²/2+(a+a²)(a+z)/2`.
The expansions, including one a derivative, are uniform on compact a intervals: truncate at z=n^(1/8), bound Taylor remainders by n^(-2) times an integrable polynomial against exp(−z), and use the exponentially small tail.

The normalized leading difference is F(a)=1−(1+2a)exp(−a), with derivative F'(a_*)=(2a_*−1)exp(−a_*)>0. It is negative for 0<a<a_* and positive for a>a_*. At a_* the ratio of the first-order correction to F'(a_*) simplifies to a_*(a_*+3)/2. This proves the stated displacement and local uniqueness.

The two scales are analogous to the [MRB near-edge window](https://github.com/eliottcassidy2000/math/blob/6ca3e5f5b7420a0e850b9a70532306adf28bdcee/05-knowledge/results/mrb_zero_edge_log_cubed_rarity_20261210.md) only in the sense that detecting the leading edge does not locate the finer switch. Here the distinct scales arise exactly because the second comparison supplies a zero at both Fourier endpoints as r approaches one.

## The next displacement term

The first correction also agrees with an [independent derivation](https://github.com/eliottcassidy2000/abstract-structures/blob/ed9f41281965c5c3d6ee4a6f7f4e3d2eb7a4442d/abstract-concepts/gold32-second-bias-switch-asymptotic.md). Keeping one more endpoint term gives
```
a_n = a_* − a_*(a_*+3)/(2n) + B/n² + O(n^(-3)),
B = (a_*^4/3 + 19a_*^3/6 + 3a_*² − 21a_*/8)/(2a_*−1)
  = 5.651047264857… .
```
For an exact coefficient check, write the normalized difference as F+G/n+H/n². The positive part of H is `145/32−3a/8+3a²/32`. The part subtracted from it is
`exp(−a)(145/32+79a/16+87a²/32+47a³/48+5a⁴/24+a⁵/4)`.
To reproduce these two polynomials, the n^(-2) coefficient from y^n is z⁴/8−z³/3 after taking out exp(−z). For the positive prefactor (after division by sqrt(2)) it is 3(z+a)²/32−z(z+a)/8. For the negative square-root prefactor it is az/4−(a+z)²/32; multiply by (a+z)−az/n and by the expansion of r^(n+1/2) whose relative second coefficient is `−a²/4−a³/3+(a+a²)²/8`. The same gamma moments as before integrate all these polynomials. Uniform O(n^(-3)) follows from the same truncation, one more Taylor order. Finally put B_1=−a_*(a_*+3)/2 and use
`B=−[H(a_*)+G'(a_*)B_1+F''(a_*)B_1²/2]/F'(a_*)`.
In n(1−q), the second coefficient is B/2, because a=2n(1−q).

## Numerical sanity check

This sums over the number of inactive steps; the proof above does not rely on numerical roots. The last column, the residual times n², stays near 5.65 at the large examples.

```js
const C=[1];for(let j=1;j<=2500;j++)C[j]=C[j-1]*(2*j-1)/(2*j);
function P(n,a,N){const e=a/N/2,b=1-e;let h=b**n,s=0;for(let i=0;i<=n;i++){if((n-i)%2===0)s+=h*C[(n-i)/2];h*=e/b*(n-i)/(i+1);}return s;}
function root(fn,l,h){for(let j=0;j<55;j++){let m=(l+h)/2;if(fn(m)>0)h=m;else l=m;}return (l+h)/2;}
const a=root(x=>1-Math.exp(-x)*(1+2*x),1,2);
const out=[31,101,301,1001,2001].map(n=>{const z=root(x=>P(n,x,n)-P(n+2,x,n),0.8,1.5);return [n,z,z-a,(z-a+a*(a+3)/(2*n))*n*n];});
console.log({a,out});
```
