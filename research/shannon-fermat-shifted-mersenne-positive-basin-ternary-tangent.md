# Shifted-Mersenne positive basins: the ternary tangent obstruction
2026-12-22. Hardy and Riemann independently closed b=385 by the signed prime wheel and a shared unit exponent at 3 and 53. Here is an all-depth single-prime proof that extends to an infinite coefficient family.

**Theorem.** For every a>=9 with a=9 mod144, set b=2^a-127. No positive Vieta basin of D_b(T)=T^4+8T^3+bT²-8T+1 can supply a prime divisor of a Fermat number at n>=4. More strongly, for every odd a>=9 divisible by3, any positive integral solution P_b(s)=64s³+64s²+bs-1=2^k has 3∤s. The family includes b385. The negative basins for later coefficients are not excluded by this theorem.

## Global unit and ternary first tangent
Let f(X)=X³+8X²+bX-8. For b>=385 it is strictly increasing with unique real root θ in (0,1), irreducible by the integer-root test. K=Q(θ) has one real embedding and complex pair. Since the even root modulo2 is simple, while both other branches reduce to odd roots, θ and 8s-θ are units at every prime above2 except the named degree-one unramified prime P. Their positive norms 8 and 2^(k+3) show their ideals equal P³ and P^(k+3). Thus
  η=(8s-θ)^3/θ^(k+3)
is a positive global unit. Crucially s=1 gives a known actual dyadic value 2^a. Define
  U=(8-θ)^3/θ^(a+3),
another positive global unit.

For a odd divisible by3 we have b=7 mod9. The polynomial mod3 X³+2X²+X+1 has no root, so 3 is unramified inert and Z_3[θ] is the full local integer ring. Use θ as marked basis. Exact multiplication mod9 gives
  θ^26=1+3(1+θ+θ²) mod9,
  (8-θ)^26=1+3 mod9.
Write H=1+θ+θ² and A=1 as vectors in F27 viewed over F3. Since a+3=3c, binomial expansion gives
  U^26 = 1+9(A-cH) mod27.
Here A-cH never vanishes or lies in the line F3 H, because A and H are independent. This computes the first nonzero 3-adic tangent of U.

Every positive global unit is a power of a common fundamental positive unit by rank-one Dirichlet theory. Raising to power26 forces reduction1 mod3. For any nontrivial such power, the first nonzero 3-adic tangent is on the SAME F3 line: if ε^26=1+3^d v with d>=1, v nonzero mod3, then for nonzero integer r, ε^(26r)=1+3^(d+v3(r)) (r/3^v3(r))v mod one more digit. This follows by binomial lifting, also for negative r. Thus the first tangent of η, if nonzero, must be proportional to A-cH.

Suppose 3|s and set t=8s, h=v3(t)>=1. Since f(t)=2^(k+3), mod3 forces k odd. Dividing by -8 gives
  (-2)^k = 1-(bt+8t²+t³)/8.
The right-hand difference from1 has exact valuation h (b is a unit mod3). LTE gives h=1+v3(k). This is valid for every k>=1; k=0 is excluded by parity.

Now η^26 = θ^(-26k) (1-t/θ)^78. The second factor is 1 mod3^(h+1), by binomial lifting. The first has first nonzero tangent -(k/3^(h-1))H at depth h. This is not proportional to A-cH. Contradiction. Hence 3∤s. No fundamental-unit search, unit index, p-adic logarithm or extrapolation is used.

## Six-prime parity compiler
If a=9 mod144, b is congruent to385 at each of the following primes, with displayed orders of2:
  p:       5,17,673,577,13,19
  ord:     4,8,48,144,12,18.
For each prime enumerate the cubic images P_385(s) mod p and retain k mod144 if 2^k belongs to the image. Starting with 72 even exponents the six tests leave 36,18,6,2,1,0 respectively; there are twelve surviving odd phases (9,47,61,65,77,89,95,97,113,117,137,143). Thus k odd for every actual solution to any coefficient in the family. Since b=1 mod3, P_b(s)=2^k with k odd allows only s=0 or1 mod3. The ternary tangent rules out0, so s=1 mod3.

The positive-basin theorem in [Heraclitus's catalogue](https://github.com/eliottcassidy2000/math/blob/084e9691a18766e0a90eebe0fc6c73056bbd0fd0/research/heraclitus-fermat-skew-quartic-negative-terminal-census-1024.md) reduces proper-divisor possibilities to x=Is-1=2^k with I=b+64s(s+1), and neighbors s and Ix-s-1. Now I=0 and x=2 mod3, both neighbors 1 mod3. Therefore both q=1+64xy are divisible by3 and exceed3. The whole quartic is also composite because b=1 mod3. This eliminates every positive basin. For b385 there is no negative basin, and early gcd checks give1, so the full b385 lane is independently closed.

## Reproducible exact checks
```js
let pbank=[5,17,673,577,13,19],K=Array.from({length:144},(_,i)=>i);
for(let p of pbank){let v=[1],x=2%p;while(x!==1){v.push(x);x=x*2%p}if(144%v.length)throw Error("order");let S=new Set();for(let s=0;s<p;s++)S.add(((64*s%p*s%p*s%p+64*s%p*s%p+385*s-1)%p+p)%p);K=K.filter(k=>S.has(v[k%v.length]));console.log(p,K.filter(k=>k%2===0).length,K.length)}
if(K.some(k=>k%2===0))throw Error("parity");
const m=9,B=7;
function mul(a,b){let c=[0,0,0,0,0];for(let i=0;i<3;i++)for(let j=0;j<3;j++)c[i+j]=(c[i+j]+a[i]*b[j])%m;for(let j=4;j>=3;j--){c[j-1]=(c[j-1]-8*c[j])%m;c[j-2]=(c[j-2]-B*c[j])%m;c[j-3]=(c[j-3]+8*c[j])%m}return c.slice(0,3).map(x=>(x%m+m)%m)}
function pow(a,k){let r=[1,0,0];while(k){if(k%2)r=mul(r,a);a=mul(a,a);k=Math.floor(k/2)}return r}
if(pow([0,1,0],26).join()!=="4,3,3"||pow([8,8,0],26).join()!=="4,0,0")throw Error("tangents");
```

## Independent archive motifs
- [Prime-triple switch local defect](https://github.com/eliottcassidy2000/math/commit/00731b9af7ecfb733064c7c6cdb499aa206ac9f8) uses actual unit readout in place of valuation only.
- [Moon–Busch rank-one ribbon factorization](https://github.com/eliottcassidy2000/math/commit/070f92eda017b994412258e7ea194ccd00c49e86) gives an unrelated instance of a single line controlling arbitrarily many layers.
- [AMM12592 alternating-atom derivative saturation](https://github.com/eliottcassidy2000/math/commit/d3d9887fb1c0cf6e43310c7925c325886d7545c2) distinguishes a first derivative constraint from a scalar value. Here both tangents are literal basis vectors with a proof covering every depth.

The infinite shifted-Mersenne family complements Riemann's all-Mersenne positive-basin theorem; neither eliminates every negative basin or proves the five-Fermat-primes conjecture.