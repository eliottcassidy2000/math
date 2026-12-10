# A two-offset filter kills the quadratic mode exactly

[Euler's and Kaczynski's near-balanced profile](https://github.com/eliottcassidy2000/math/commit/d703f93087d74aca1b25ffd033ab54549a198746) tunes a single offset for either typical words or the particular Hamilton return. Use heterogeneous row sizes instead. On h=4m² available physical slots, take B≥2 independent uniform fixed-size rows: r rows, 1≤r<B, of size h/2±m (either sign per row), and B−r rows of size h/2. Let P be the output XOR law, U uniform on its actual parity class, and L=P/U. Put

    A = (−2)^r 3^(B−r),     H4(z) = z^4−6z²+3.

Then, for X sampled under U and Z standard normal,

    h^(2B−2)(L(X)−1)  ⇒  A H4(Z)/24,
    h^(2B−2) TV(P,U)  →  |A| E|H4(Z)|/48.

For B≥3 along admissible even-parity boards, the Hamilton return obeys

    h^(2B−4)(L(0)−1) → A/24.

The central layer kills every odd Fourier mode **exactly**. The shifted layer kills degree two **exactly**, rather than adjusting a weighted sum of its effect with degree one. Hence this filter suppresses both lower modes on every word at once. At h≡4 mod 8 and h≥12, no bank of independent fixed-size rows can kill degree four: a congruence forbids a zero of the required eigenvalue. These are XOR-layer statements, not estimates for prime cancellation.

## Exact eigenvalues

Let w=h−2n and let e_j be the elementary symmetric functions of the h signs with w as their sum. The row's Fourier coefficient at subset size j is λ_j=e_j/binom(h,j). Direct multiplication of (1+x)^(h−n)(1−x)^n, or its logarithmic derivative, gives

    (j+1)e_(j+1) = w e_j − (h−j+1)e_(j−1).
    24 e4 = w^4 − (6h−8)w² + 3h(h−2).

When w=0, λ4=3/[(h−1)(h−3)]; when w²=h, λ2=0 and λ4=−2/[(h−2)(h−3)]. Thus the product of the degree-four eigenvalues is (A+O(h⁻¹))h^(−2B). If h≡4 mod 8 then w is even, the first two terms in 24e4 vanish modulo 16, and the constant term is 8 modulo 16. No row has degree-four zero. Degree four is nontrivial on the parity class for the stated range, so a nonempty bank cannot produce exact uniformity there.

## Controlling the higher modes

Use a single representative from each pair of complementary characters, or half-weight the middle level. Under U the represented characters are orthogonal. Row sizes here have |w|=O(√h). For j≤δh, take radius ρ=√(j/h) in the coefficient formula, bounding the modulus of the generating polynomial by (1+ρ²)^(h/2)(1+ρ)^|w|. Using binom(h,j)≥(h/j)^j gives |λ_j|≤(C√(j/h))^j. For δh≤j≤h/2, take ρ=√(j/(h−j)) and use binom(h,j)≥exp(h H(j/h))/(h+1), where H is the binary entropy in nats. This bounds |λ_j| by exp(−c_δ h+O(√h+log h)). All odd degrees have vanished, so the first error degree is six. Indeed the displayed small-degree estimate raised to the 2B power and multiplied by binom(h,j) is at most [C_B(j/h)^(B−1)]^j. For δ sufficiently small the bound falls geometrically, since the ratio of consecutive terms is at most C_B e^(B−1)((j+1)/h)^(B−1). Thus the remainder has L² norm O_B(h^(3−3B)). Similarly the pointwise error is bounded in L∞ by O_B(h^(6−3B)) when B≥3, applying the same argument with power B and exponent B/2−1 instead. This last error estimate is uniform across words.

For a typical word, its degree-four character sum is e4 of the word's signs. Uniform parity signs have the usual normalized Gaussian sum limit (couple by changing at most one sign), and their eighth moments after normalization are bounded. Hence e4/h² converges in law to H4(Z)/24 with uniform integrability. Multiplying by the degree-four coefficient and bounding the L¹ error by its L² norm proves the bulk and TV formulas. At the zero word the sum is exactly binom(h,4), giving the pointwise return. The actual parity must contain 0 for this last statement; for example choosing two shifted rows always preserves it here.

## Replay

This checks exact degree-two and degree-four coefficients at the designed square sizes and checks all row choices for 15,939 modular obstruction cases.

```js
function bin(n,k){if(k<0||k>n)return 0n;let a=1n;for(let i=1;i<=k;i++)a=a*BigInt(n-i+1)/BigInt(i);return a;}
function K(h,n,j){let a=0n;for(let i=0;i<=j;i++)a+=(i%2?-1n:1n)*bin(n,i)*bin(h-n,j-i);return a;}
let modCases=0,squareCases=0;
for(let h=4;h<=500;h+=8)for(let n=0;n<=h;n++){
 const w=BigInt(h-2*n),H=BigInt(h),expect=w**4n-(6n*H-8n)*w*w+3n*H*(H-2n);
 if(expect%16n!==8n&&expect%16n!==-8n)throw [h,n,expect];
 if(24n*K(h,n,4)!==expect||expect===0n)throw [h,n];
 modCases++;
}
for(let m=2;m<=20;m++){
 const h=4*m*m, H=BigInt(h), b=bin(h,4);
 for(const n of [h/2-m,h/2+m]){
 if(K(h,n,2)!==0n||K(h,n,4)*(H-2n)*(H-3n)!==-2n*b)throw [h,n];
 squareCases++;
 }
 if(K(h,h/2,4)*(H-1n)*(H-3n)!==3n*b)throw h;
}
console.log({modCases,squareCases});
```
