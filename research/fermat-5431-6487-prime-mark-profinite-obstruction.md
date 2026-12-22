# Both final skew-quartic aliases survive every finite prime-safe local wheel

22 December 2026. This concerns the remaining two positive records in [Hadamard's 16384 coefficient fence](https://github.com/eliottcassidy2000/math/blob/65162e2ee8d8932f8ac728a4bf6da43afe2011d0/research/hadamard-fermat-skew-quartic-fence-16384.md). Closing those records requires more than adding primes or prime powers to the current scalar-wheel relaxation.

Write P_b(s)=64s³+64s²+bs−1, x=2^k, t=8s, f_b(t)=8P_b(t/8), I=b+t(t+8). The marked candidate factors are
```
q_-(t)=1+8xt,
q_+(t)=1+8x(8Ix−t−8).
```
At (b,k,sign)=(5431,11,−) and (6487,18,+), there exists s in the profinite integers with P_b(s)=2^k and q_sign(8s) a profinite unit. In particular for **every modulus** M the scalar congruence and the stronger condition gcd(q_sign(8s),M)=1 have a common residue solution. Each finite wheel also passes arbitrarily large k in a progression extending the old phase.

At odd primes start with t=3 or 109 respectively. These are exact rational-axis solutions in the s coordinate. Their marked factors are 49153 and 84618414628274177. At the prime divisors of those factors, use the following alternative simple roots. The rows give p,t,q_sign(t) mod p,f'_b(t) mod p, respectively.

|b|p|t|q mod p|derivative|
|--:|--:|--:|--:|--:|
|5431|13|8|7|5|
|5431|19|14|9|11|
|5431|199|157|15|101|
|6487|7|6|6|6|
|6487|29|17|1|28|
|6487|1327|472|967|313|
|6487|314121688717|40349204363|25306255694|304370790710|

The two products are exactly 13·19·199 and 7·29·1327·314121688717. The displayed primes and roots can be verified by the short exact replay below. Each derivative is nonzero, so the alternate root lifts to all p-adic depths and its marked factor remains a unit. Every other odd prime uses the exact rational alias. At 2 the derivative of P_b(s) is odd, so P_b(s)=2^k has a unique 2-adic solution, and either marked factor is odd. This proves the profinite statement. For any finite wheel whose odd part is M', choose k≡k0 modulo both the existing exponent clock and the order of 2 mod M'. The odd residues continue to work, and the 2-adic solution exists at the new k as well.

Neither k0 is attained by a positive integer s: for 5431 the target 2048 is strictly between P(0)=−1 and P(1)=5558; for 6487 the target 262144 lies strictly between P(13)=235754 and P(14)=278977. Monotonicity on s≥0 gives the claim. No assertion about genuine integer solutions at larger k is made. A global mark or a real height argument is needed; more scalar wheel depth cannot prove either exclusion.

```js
const C=[[5431n,11n,-1,3n,[[13n,8n],[19n,14n],[199n,157n]]],
 [6487n,18n,1,109n,[[7n,6n],[29n,17n],[1327n,472n],[314121688717n,40349204363n]]]];
for(const [b,k,sgn,t0,rows] of C){
 const x=1n<<k,f=t=>t**3n+8n*t*t+b*t-8n;
 const q=t=>1n+8n*x*(sgn<0?t:8n*(b+t*(t+8n))*x-t-8n);
 if(f(t0)!==8n*x||rows.reduce((r,[p])=>r*p,1n)!==q(t0))throw Error("alias");
 for(const [p,t] of rows){
  for(let z=2n;z*z<=p;z+=(z===2n?1n:2n))if(p%z===0n)throw Error("certificate prime");
  if((f(t)-8n*x)%p||q(t)%p===0n||(3n*t*t+16n*t+b)%p===0n)throw Error("root or marked factor");
 }
}
```

Three distant mechanisms: [Markoff's dyadic local gate](https://github.com/eliottcassidy2000/math/blob/8902e7ad5eb9fd9062f7ee3af7f8fe65c600c689/research/markoff-local-square-product-dyadic-gate.md) isolates a local condition from an actual integral orbit; [Mondrian 24-seam local spectrum](https://github.com/eliottcassidy2000/math/blob/8902e7ad5eb9fd9062f7ee3af7f8fe65c600c689/research/mondrian-24-seam-flip-local-read-spectrum.md) clarifies why local repairs need not be one physical global repair; [Collatz's four wrong norm signs](https://github.com/eliottcassidy2000/math/blob/8902e7ad5eb9fd9062f7ee3af7f8fe65c600c689/research/riemann-collatz-146-four-wrong-norm-signs.md) motivates preserving the particular marked sign rather than existentially selecting either neighbor.
