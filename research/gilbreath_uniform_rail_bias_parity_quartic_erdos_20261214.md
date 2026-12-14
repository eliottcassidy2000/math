# The quartic rail-bias correction alternates with half-width parity

**PROVED for fresh uniform folds.** Let p_m be the even-only descent probability from width 2m in [Hadamard's marked bias recurrence](https://github.com/eliottcassidy2000/math/commit/211cb35f3ee3028a8917833d53dab2fb233de758). Use [Euler's exact leading constant](https://github.com/eliottcassidy2000/abstract-structures/commit/84e97ef4bdceca3bc848b8a3dbae6bbafeb09766) and [Hadamard's cancellation and spectral strip](https://github.com/eliottcassidy2000/math/commit/8c30b21ddba967c9519d0ad46a2e04c37675e672). Put A=1/(4 log 2−2). Then
```
p_m = A/m² + A·((-1)^m − 1/8)/m⁴ + O(m^(-4.1)).
```
In particular the two quartic coefficients are 7A/8 and −9A/8, not a single coefficient.

## Cut-point correction

In the F_m=m²p_m recurrence write L_m[F] for the weighted average on j=max(i,m−i) with 1≤i<m and weights m²/((2m−1)j²). Write W_m=L_m[1]. Euler–Maclaurin for f(x)=x^−2 gives
```
Σ_(i=1)^(m−1) f(max(i,m−i))
 = 2/m − 1/m² + (1/3 + 2(-1)^m)/m³ + O(m^−4).
```
For even m use twice the trapezoidal sum on [m/2,m], then subtract f(m) since the far endpoint is omitted. The derivative correction is (f'(m)−f'(m/2))/6=7/(3m³). For odd m the sampled j are midpoints of the unit bins covering [m/2,m−1/2]. Twice that integral is 2/m−f(m)+f'(m)/4+O(m^−4). Twice the midpoint correction is −(f'(m)−f'(m/2))/12+O(m^−4). These combine to −5/(3m³). Remainders at the stated order follow from the next derivative bounds on the half-bank.

Therefore W_m=1+(1/6+(-1)^m)/m²+O(m^−3). Also L_m[j^−2]=(7/3)/m²+O(m^−3), by integrating x^−4 on [m/2,m] with leading multiplier m. Finally L_m[(-1)^j j^−2]=O(m^−3), by the alternating sum estimate, with the possible half endpoint treated separately.

These identities show that the ansatz a_m=A+A((-1)^m−1/8)/m² satisfies a_m−L_m[a]=O(m^−3). In fact the alternating correction cancels the alternating forcing directly, and the scalar coefficient solves B=A/6+(7/3)B, giving B=−A/8.

## Transfer through the same renewal strip

Let E_m=F_m−a_m; the previous O(m^−4) estimate for p_m already gives E_m=O(m^−2). For t≥0 put E(t)=E_floor(exp(t)), zero-extended to the left. With the same probability kernel k(y)=e^y on [0,log 2], the step-bin versus exact recurrence weights have total absolute discrepancy O(m^−1) over the half-bank. Applied to E_j=O(m^−2), and using E_m−L_m[E]=O(m^−3), this gives R=E−k*E=O(e^−3t).

Use Hadamard's strip estimate for v=Σ_(j≥2) k^{*j}: v(t)=1/μ+O(e^(-2.1t)), μ=2 log 2−1. In E=R+k*R+v*R the limiting constant is (1/μ)∫R=0 because E tends to zero. The tail of the constant convolution is O(e^−3t); the gapped remainder convolved with R is O(e^(-2.1t)). Thus E_m=O(m^(-2.1)); divide by m².

An integer fixed-point diagnostic of the recurrence (truncation at 65 decimal places; illustrative, not used in the argument) prints m⁴(p_m−A/m²):
```js
const scale=10n**65n;
let log2=0n,pow=3n;
for(let j=0;j<80;j++,pow*=9n)log2+=2n*scale/(pow*BigInt(2*j+1));
const A=scale*scale/(4n*log2-2n*scale),p=[0n,scale],S=[0n,scale];
for(let m=2;m<=65537;m++){
 const j=m>>1,M=BigInt(m);
 p[m]=(2n*(S[m-1]-S[j])+(m%2?0n:p[j]))/(2n*M-1n);
 S[m]=S[m-1]+p[m];
 if([1024,1025,8192,8193,65536,65537].includes(m))
 console.log(m,Number(M**4n*p[m]-M**2n*A)/Number(scale));
}
```
The two predicted limits are about 1.132556 and −1.456143. This correction is a property of the random benchmark, not a claim about the anchored prime array.
