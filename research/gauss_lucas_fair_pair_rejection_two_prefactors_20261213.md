# Two parity-dependent prefactors for fair pair-tile rejection

Read [Littlewood's full-pair matching atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/6f4b4fbc4679b04ef4c55d4e5e9ca829f7916cfc), [Weil's spectral rate](https://github.com/eliottcassidy2000/math/commit/1cfa8070f339300abf13c02218d209369963d17d) and [Hadamard's critical triple-tile calculation](https://github.com/eliottcassidy2000/math/commit/3ef093ab0e4150e894acb99b5d9656beef017791). The pair maximum lies at two distinct phases, not at a single critical phase. Its oscillation survives integration because the coefficients live on a lattice.

Let R_m be the optimum offline fair-rejection probability for the apex XOR of m disjoint pair-ANDs at coin bias 1/2. Littlewood's matching realizes it with one word-dependent transposition, and shell counting gives the coefficient absolute sum of ((1+2z-z²)/4)^m. Put Z standard normal and F(t)=|cos(t)|+|sin(t)|. Then

    R_m = 2^(-m/2) ( C_m + o(1) ),
    C_even = 2^(1/4) E F( π/8 - Z²/2 )   ≈ 1.46731982,
    C_odd  = 2^(1/4) E F(-π/8 - Z²/2 )   ≈ 1.58309558.

The constants are strictly different. In the literal full-pair Lucas family the number of tiles is a power of two, so only the even asymptotic is relevant there. The odd branch is for the general full-pair tiling model. No online deadline or prime distribution is asserted.

## Proof

Center the coefficient integral at exponent m. The one-tile centered symbol is h(t)=(1-i sin t)/2. Its modulus peaks only at ±π/2, with ρ=1/√2. At t0=π/2 the value is ρ exp(-iπ/4) and its logarithm has quadratic term -α (t-t0)²/2 with α=(1-i)/2. At -π/2 the expansion is conjugated. With x=k/√m, Gaussian evaluation in the coefficient integral gives

    [z^(m+k)] P(z)^m / ρ^m
       = (2/√m) Re[ exp(-i(mπ/4 + kπ/2)) φ_α(x) ] + o(m^(-1/2)),
    φ_α(x) = exp(-x²/(2α))/sqrt(2πα),

uniformly for x in any fixed compact interval. To justify the error, take t-t0=u/√m at each peak; the absolute integrands there are bounded by a fixed real Gaussian and the rescaled complex phases converge. The factor exp(-ixu) has modulus one, so the error is uniform. Away from fixed peak neighborhoods the integral is exponentially small.

Since 1/α=1+i and arg α=-π/4, the phase of φ is π/8-x²/2. Split k into its four residue classes before summing absolute values. Their Riemann sums combine to F(π/8-mπ/4-x²/2), not to a continuous cosine average. F has period π/2, hence only m parity remains. To extend the Riemann sums off compacts, use Parseval on the derivative of (h/ρ)^m. Its squared norm is O(m^(1/2)), since the derivative at each peak vanishes linearly and the modulus decays quadratically there. Cauchy–Schwarz with the sum of 1/k² for |k|>T√m gives an O(T^(-1/2)) absolute-sum tail uniformly in m. Take T to infinity.

For strict inequality, expand F(t)=4/π-(8/π) Σ_(j>=1) cos(4jt)/(16j²-1). In the difference C_odd-C_even only odd j survive. The sign is that of an alternating series beginning positive, whose magnitudes are (-Im (1+4ij)^(-1/2))/(16j²-1). They strictly decrease: with R=sqrt(1+16j²), the squared imaginary part is (R-1)/(2R²), strictly decreasing for R>2. Hence C_odd>C_even without numerical quadrature.

## Replay
The integer coefficients before normalization give exact absolute sums; the displayed decimals are rounded ratios or quadrature, not used in the proof.
```js
let a=[1n];
for(let m=1;m<=1201;m++){
 const b=Array(a.length+2).fill(0n);
 a.forEach((x,i)=>{b[i]+=x;b[i+1]+=2n*x;b[i+2]-=x;});
 a=b;
 if([50,51,200,201,600,601,1200,1201].includes(m)){
  const s=a.reduce((u,v)=>u+(v<0n?-v:v),0n);
  const k=Math.floor(1.5*m)-45;
  console.log(m,Number(s>>BigInt(k))/2**(1.5*m-k));
 }
}
```
Normalized values at 1200 and 1201 are respectively 1.467657751 and 1.583457720.
