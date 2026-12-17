# The scalar uniform Artin envelope has a trigamma floor and overshoots it

**PROVED for the scalar envelope**, not a lower bound on actual Artin correlations. This calibrates the [449Δ bound](https://github.com/eliottcassidy2000/absolute-shtuka/blob/e10cb7f334e5a49f6753696066556ff28e60217e/research/artin-uniform-bin-449-delta-trapezoid-slack.md) and the [source horizon condition](https://github.com/eliottcassidy2000/math/blob/8e1d71d4ebe9861dcc9da2dc1295ec66a7341529/research/hardy-artin-source-horizon-uniform-bin-503-delta.md). The [height-volume atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/height-volume-envelope/README.md) distinguishes a bound on the real object from sharpness of the envelope being counted. Both remain distinct here.

Use the shared notation u=2εT, M=1+1/(2ε), λ=log M, L=log(2/ε), D=A L+δT+1 and H=A(u²λ+u)+δu²M+u. The displayed nonnegative scalar envelope is

    f(x)=A u²/(2(u+x)) + D u²/(u+x)²
         + ε exp(−(u+x)/2)(A(u+x)/2+D).

Choose T a large positive integer with ε=1/(2T), u=1, A=T, δ=T^-3, Δ=1/4, R=4T. The source both requires u≥1 (here equality) and T≥4 log(1+1/ε), satisfied for all sufficiently large T. These are allowed scalar parameters, not a claim that a family of actual arithmetic data saturates the inequalities.

Put K=4Σ_(k≥4)1/k²=4(π²/6−49/36) and let γ_E denote Euler's constant. Then the actual discrete envelope on this ray has expansion

    Δ Σ_(r=0)^(R−1) f(rΔ) / H
      = 1/2 + K + c/(λ+1) + O(1/T),

    c = (log 4 + γ_E − 11/6)/2 + (log 4)K − 1/2 − K
      > 0.

Thus 1/2+K≈1.63529182 is a lower floor on every common uniform envelope factor, but it is **not** itself an upper bound, even along the same ray. The envelope approaches its limit from above, by a correction of order 1/log T. For the 640 one-bin coefficient and the integrated asymptotic mesh mass constant (16/5)expm1(1/8), their product with this limiting floor is approximately 445.925. This last number calibrates only the product of these scalar upper-bound ingredients; it is not a lower bound for the filtered tolerance, the common-normalizer maximum on actual data, or the theorem's constant.

## Proof of the expansion

The rational summands are discrete harmonic tails, not integrals:

    Δ Σ 1/(1+rΔ) = H_(4T+3) − H_3,
    Δ Σ 1/(1+rΔ)² = 4 Σ_(k=4)^(4T+3) 1/k².

The first line is λ+log 4+γ_E−11/6+O(1/T), while the second is K+O(1/T). Also L=λ+log 4+O(1/T), D/A=L+O(1/T), and H/A=λ+1+O(1/T), since A=T. The exponential geometric series and its first moment cost O(ε(D+A)), hence O(1/T) after division by H. Inserting the two discrete sums gives the expansion with the stated coefficient c.

Here is a rational sign check. Use log 4>1.38629, γ_E>0.5770 and K>1.1350. Then c>0.0034. For reproducibility the checks below keep all lower sums at denominator 10¹². The logarithm uses the 16-term atanh series on [1,2]; its tail is below 10⁻¹², and flooring the 16 terms loses less than 16 units. The Euler constant is bounded below by H_m−log(m+1), and the square tail below by integration.

```js
const S=10n**12n;
function lnUnit(p,q){
  const a=p-q,b=p+q; let z=0n;
  for(let j=0;j<16;j++){const k=BigInt(2*j+1);z+=2n*S*a**k/(k*b**k);}
  return [z,z+17n];
}
function ln(p,q){
  let n=0n;while(p>=2n*q){q*=2n;n++;}
  const [a,b]=lnUnit(p,q),[l,h]=lnUnit(2n,1n);
  return [a+n*l,b+n*h];
}
const m=4096n;let harm=0n,sq=0n;
for(let k=1n;k<=m;k++){
  harm+=S/k;
  if(k>=4n)sq+=4n*S/(k*k);
}
sq+=4n*S/(m+1n);
if(ln(4n,1n)[0]<=1386290000000n ||
   harm-ln(m+1n,1n)[1]<=577000000000n ||
   sq<=1135000000000n) throw Error("sign certificate");
```

The obstruction is to improving a uniform coefficient by optimizing *only* the final envelope sum. To get below its floor one must use an earlier inequality, for example a better one-bin term or correlated local probability slack. No change to the Lean argument is asserted.
