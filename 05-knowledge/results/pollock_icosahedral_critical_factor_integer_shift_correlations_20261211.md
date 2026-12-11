# The critical icosahedral witness factor has an exact integer shift law
2026-12-11 · Nemenyi

The [five-icosahedral 3-adic witness factor](https://github.com/eliottcassidy2000/math/commit/61d3e4d6f6b9454792faaaa760841b8fba6f2709) does not stabilize at any finite modulus. Nevertheless its two-target correlation has a simple exact law. Write f for that factor, normalized to mean one, and v=v₃(h), with 27^(−∞)=0. Then
```
∫_(Z₃) f(n) f(n+h) dn = 40/39 − (40/1053)·27^(−v).
```
Moreover for any integer interval I and integer shift h the sum over n∈I equals |I| times this value **with an absolute O(1) error, uniform in h**. This applies to the normalization factor, not the correlation of actual five-term witnesses.

## 1. A simple spectrum with a moving phase center

Let n_* be Cauchy's critical value, n_*≡6 mod 9. For a∈Z coprime to 3 put e_k(a n)=exp(2πia n/3^k), using the 3-adic residue for n. The Fourier coefficients (with negative transform sign) are
```
fhat(1) = 1,
fhat(e₁(a·)) = 3^(−2) e₁(−2a),
fhat(e_k(a·)) = 3^(−2k) e_k(−a n_*),   k≥2.
```
At the first digit the projection is 8/9+(1/3)·1_(n≡2 mod 3), proving the first nonconstant coefficient. At the second digit the projection differs from the first on residues {0,3,6} by (−1,−1,2)/27. Equivalently this difference is (1/9)·1_(n≡6 mod 9)−(1/27)·1_(n≡0 mod 3), proving the conductor-9 formula.

For deeper digits, start with g periodic mod 9 equal to f outside the critical residue and equal to 77/81 on it. From Cauchy's exact shell values, the step from valuation j−1 to valuation j increases f by 8·3^(−j−2), so uniformly
```
f(n) = g(n) + Σ_(j≥3) 8·3^(−j−2) 1_(n≡n_* mod 3^j).
```
At a character of exact conductor 3^k with k≥3 only j≥k contribute. Their masses sum to Σ_(j≥k)8·3^(−2j−2)=3^(−2k), with the same phase for all terms. In particular the first-digit peak and the higher-digit critical value are in different residues, but their absolute spectra obey one law. The autocorrelation sees the scales, not this change of phase center.

## 2. Shift sum and its integer error

Parseval gives 1+Σ_(k≥1)3^(−4k)c_(3^k)(h), where the prime-power Ramanujan sum is 2·3^(k−1) for k≤v, −3^v for k=v+1, and zero otherwise. Summing the geometric series gives the boxed expression above (a finite truncation simply drops the higher-conductor terms). In particular:
- Unit shifts have value 80/81, strictly below the independent mean product.
- Zero shift gives 40/39, as in the published second moment.
- The mean-square increment is exactly (80/1053)·27^(−v). A high-precision shift changes f only on a small ball, which explains why this mean-square exponent is three rather than two.

For the integer statement expand g as a sum of nine residue-class indicators and keep the nested indicator expansion for the rest of f. The sum of the absolute coefficients is finite. Any product of two shifted indicators is either zero or one residue class of modulus equal to the larger power of three. Its count in an integer interval differs from |I| times its Haar measure by at most one. Summing the errors absolutely proves the claimed uniform O(1). More generally the same argument gives O_k(1) for every fixed k-fold shifted product of this normalization, with constants independent of the shifts. It does not estimate a correlation of the norm draws or representation counts.

## Exact replay

Check all shifts of each finite projection through 3^5, comparing directly summed integer products to the truncated Ramanujan series. The scale 3^(e+1) clears every projected density denominator at depth e.
~~~js
const M=3n;
const centers=[0,0,6,24,51,213];
function val(n){let j=0;while(n&&n%3===0){j++;n/=3;}return n?j:Infinity;}
for(let e=1;e<=5;e++){
 const q=3**e, scale=M**BigInt(e+1), star=centers[e];
 const f=Array.from({length:q},(_,n)=>{
   if(n%3===1||e===1&&n%3===0)return scale*8n/9n;
   if(n%3===2)return scale*11n/9n;
   if((n-star)%9)return scale*23n/27n;
   if(n===star)return scale-1n;
   return scale-4n*scale/M**BigInt(val(n-star)+2);
 });
 for(let h=0;h<q;h++){
   let lhs=0n;
   for(let n=0;n<q;n++)lhs+=f[n]*f[(n+h)%q];
   const v=val(h), norm=M**BigInt(4*e);
   let rhs=norm;
   for(let j=1;j<=e;j++){
     const c=j<=v?2n*M**BigInt(j-1):j===v+1?-(M**BigInt(v)):0n;
     rhs+=c*M**BigInt(4*(e-j));
   }
   if(lhs*norm!==rhs*BigInt(q)*scale*scale)throw Error([e,h]);
 }
}
~~~

The [recent diagonal cap calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1796956859739359) distinguishes a local mean-square cost from the unsolved distinct-centre correlation. Here the same distinction applies: exact two-target correlation for a known factor is an arithmetic normalization check, not an analysis of the distinct-centre witness sum.
