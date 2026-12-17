# Nine is the exact Gaussian threshold for rank-four parity dependencies

[Hadamard's simplex obstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/9ba79b2dd678c8a7306d322577ad7a22c5368e0d/research/random-chowla-rank-four-simplex-obstruction-nine-to-eleven.md) proves that minimum dependency weight eight fails in dimension four. **Nine suffices.** Unlike the [rank-three proof](https://github.com/eliottcassidy2000/math/blob/3086bcdf45aaa6e440069915308691bd1dc372f3/research/random-chowla-rank-three-seven-exact-gaussian-threshold.md), this requires no type census. A parity-and-mass restriction on the eight checks incident to the largest row yields three scalar tests. For comparison, the same first-derivative criterion gives sufficient weights 12 at rank five and 14 at rank six, without sharpness claims there.

These are uniform bounds for weighted abstract random sign characters with arbitrary frozen signs, not estimates for fixed Liouville.

## The first-derivative test

Use the positive Fourier envelope

    F = log(1+Σ_a p_a) − Σ_i D(z_i),
    p_a = ∏_(i:a·v_i=1) z_i,
    D(z)=((atanh z)^2+log(1−z²))/2,

with nonzero dependency labels a, named generator columns v_i, and z_i=|tanh(t w_i)|. It bounds the log surplus over the independent Gaussian moment. A positive maximum of F occurs below z_i=1, since the log term is bounded and D diverges there. At its largest z>0 the row has nonzero type v; a zero-type row would only incur cost. Stationarity implies

    h(z) := z(atanh z−z)/(1−z²) = B/(1+B+C) ≤ B/(1+B),

where B is the sum of products from checks incident to v and C the sum from the other checks. The cap p_a≤z^d_a uses its actual dependency weight d_a.

## Three possibilities in rank four

Let n be the number of nonzero columns and m the multiplicity of v, with m≥1. There are eight checks in the incident affine plane A={a:a·v=1}. Every other nonzero type occurs in exactly four of these eight checks, while v occurs in all eight. Thus their total weight is 4(n+m). All 15 check weights total 8n, so the seven nonincident weights sum to 4(n−m).

Weight parity is linear in a, since it is the dot product of a with the XOR of all columns. On A, therefore, either four weights are even, all are even, or all are odd.

* If at least four are even then B≤4z^9+4z^10.
* If all are odd, they cannot all equal nine. Otherwise 4(n+m)=72, so n+m=18 and the seven nonincident checks total at most 64. But then the parity functional is exactly a·v: a linear functional equal to one throughout A must equal this one. All seven nonincident weights are therefore even and at least ten, requiring at least 70.
* In the all-odd case the incident excess over 72 is now a positive multiple of four. Thus either at least two weights are eleven or more, giving B≤6z^9+2z^11, or one weight is at least thirteen, giving B≤7z^9+z^13.

All three caps b(z) satisfy h(z)>b(z)/(1+b(z)) for 0<z<1 by the rational certificate below. This contradicts stationarity. The same calculation checks the simple caps 16z^12 and 32z^14 at higher ranks.

## Integer certificate

Expand h(z)/z^4 as a positive series with coefficient H_j=Σ_(k=1)^(j−1) 1/(2k+1) at z^(2j−4), for j≥2. On each of the 512 intervals [a/512,(a+1)/512], lower-bound h/z^4 by the j≤18 truncation evaluated at the left endpoint. Upper-bound b(z)/(z^4(1+b(z))) by using the right endpoint in b(z)/z^4, and the left endpoint in 1+b(z). All five comparisons on each interval are strict. No transcendental numerical evaluation is used.

```js
const Q=512n,J=18;
const den=Array.from({length:J-1},(_,k)=>BigInt(3+2*k)).reduce((a,b)=>a*b,1n);
const H=[];let s=0n;
for(let j=2;j<=J;j++){s+=den/BigInt(2*j-1);H[j]=s;}
const com=den*Q**BigInt(2*J-4);
const polynomials=[[[4,9],[4,10]],[[6,9],[2,11]],[[7,9],[1,13]],[[16,12]],[[32,14]]];
for(let a=0n;a<Q;a++){
 let P=0n;
 for(let j=2;j<=J;j++)P+=H[j]*a**BigInt(2*j-4)*Q**BigInt(2*J-2*j);
 for(const terms of polynomials){
  const d0=Math.max(...terms.map(x=>x[1])),D0=BigInt(d0);
  const evalAt=b=>terms.reduce((t,[c,d])=>t+BigInt(c)*b**BigInt(d)*Q**BigInt(d0-d),0n);
  const lo=evalAt(a),hi=terms.reduce((t,[c,d])=>t+BigInt(c)*(a+1n)**BigInt(d-4)*Q**BigInt(d0-d+4),0n);
  if(P*(Q**D0+lo)<=com*hi)throw Error([String(a),terms].join(';'));
 }
}
console.log(polynomials.length*Number(Q));
```

With minimum weight nine there are no weight-one or weight-two dependencies, so the Gaussian variance proxy is also the exact variance. The simplex example at eight shows the threshold cannot be reduced.

## Archive transfers

- [The exact conductor slice](https://github.com/eliottcassidy2000/math/blob/5c5d26461212d4f57343159799cb0592e204c3f8/research/grh-primitive-slice-exact-denominator-and-integral-image.md) distinguishes the marked native slice from ambient aggregation. Here the incident affine plane, not just the global weight distribution, forces both parity and mass.
- [Pooled read-two components](https://github.com/eliottcassidy2000/abstract-structures/blob/6b9f2c876aeb50969b9ca020a4fd0d18d69a2364/research/twin-pooled-read-two-component-parity-law.md) split on true row incidence. The rank-four bound preserves that named incidence even when dependencies overlap.
- [Squarefree-gate rectangle ensembles](https://github.com/eliottcassidy2000/math/blob/195a4e0dd98aa9e03e351c6a2d8af55ed1647224/research/twin-chowla-squarefree-four-cycle-uniform-rectangle-ensemble.md) similarly separate counting actual positive dependencies from deterministic cancellation. The new exact Gaussian threshold does not promote either model to an estimate on actual primes.
