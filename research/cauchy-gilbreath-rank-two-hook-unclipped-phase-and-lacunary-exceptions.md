# Rank-two hook: exact unclipped valuation through a 4932-digit exponent cutoff

This continues [Weil's unique 2-adic exponent phase](https://github.com/eliottcassidy2000/math/blob/d9b3a0201de6aef9793f68920480c5b1ae3cd84b/research/weil-gilbreath-hook-cubic-fingerprint-unique-two-adic-exponent-root.md) and [Hardy's exact finite-stage defect](https://github.com/eliottcassidy2000/math/blob/00625a6f1750cf19972d01307fb625d206a18ebe/research/hardy-cubic-fingerprint-rank-two-hook-2adic-phase.md). It is a statement about the recursive signed-extinction fingerprint of C_(2^a) x C2, not all-type injectivity or a prime-gap lift.

Let T_1=3,V_1=0 and

    T_(a+1)=T_a^2+2,
    V_(a+1)=T_a V_a+1,
    1-p=2 V_a/T_a.

Write rho for Weil's odd 2-adic phase; Hardy proves for odd a>=3 that the finite-stage difference between V_a and the phase model has valuation exactly a+3. Thus whenever v2(a-rho)<a+2, the exact untruncated formula is

    v2(V_a)=1+v2(a-rho).
    
Even a has v2(V_a)=0.

## 1. A sparse obstruction at every precision

Let E be the positive odd exponents a>=3 for which v2(a-rho)>=a+2. These include every possible disagreement with the untruncated valuation formula. An exact cancellation as in Hardy's statement requires equality v2(a-rho)=a+2; if the valuation is larger, the finite-stage error dominates and no cancellation occurs.

If a<b belong to E, both a and b are congruent to rho mod 2^(a+2), so

    b >= a+2^(a+2).

Hence all possible exceptional exponents (even those where the transport actually dominates instead of cancelling) are super-lacunary. Their count through X is O(log* X). In binary, writing ell=bitlength(a), the condition requires that the lower a+2 bits of rho encode the small integer a, so bits ell through a+1 all vanish. For the narrower cancellation condition, bit a+2 must be one. This is an exact digit-run characterization for the possible exceptions, not a normality conjecture for rho.

## 2. Compute a fixed-precision root once

Choose K even, N=K+3 odd, and work modulo 2^(K+2). Iterate the true variable recurrence only up to N. The exact estimates in the cited proofs give T_N=tau there and 1+(tau-1)V_N equal to C tau^(N-1) there, where tau is the fixed point and C the normalized affine transport limit. Let gamma=tau^2, with v2(gamma-1)=3. Starting from Y=1+(tau-1)V_N, successively multiply by gamma^(2^i) if bit i+3 of the current Y is one, for i=0,...,K-2. This gives Y gamma^shift=1 mod 2^(K+2) and hence

    rho = N+2 shift mod 2^K.

Every step toggles exactly the currently relevant bit and leaves all earlier bits intact. There is no recomputation of the nonstationary prefix at each precision. Total work is O(K) modular multiplications on O(K)-bit integers.

I used K=16384. The least nonnegative root representative R has 16384 bits and 4932 decimal digits, with high and low 64-bit hexadecimal words ad39fff98328ae79 and 54a12483c0c1f919. Its decimal leading 25 digits are 8050511592916215044369130. The last 79 bits agree with Weil's k=80 residue. Direct variable recurrence checks for all 2<=a<=16387 find no deviations from the untruncated formula, no members of E, and largest v2(V_a)=15, at a=14617.

For every a with K<=a<R, a is not congruent to rho mod 2^K; hence v2(a-rho)<K<=a, which puts it strictly before the error threshold. The direct checks cover the remaining exponents. Therefore the untruncated formula holds for **every 2<=a<R**, with R>2^16383. No possible exception of either type occurs before R.

## 3. Exact record on the huge interval

On that entire interval all odd exponents have v2(V_a)<=K, since no a<R agrees with rho through K bits, and the direct small checks have much smaller valuation. There is exactly one positive a<R agreeing through K-1 bits, namely

    a*=R-2^(K-1).

The high bits above certify a*>K. Thus v2(V_a*)=K exactly. The sharp maximal valuation of the fingerprint's deficit 1-p on 2<=a<R is **16385**, attained uniquely at a*. This exponent has 4932 decimal digits beginning 2101854116130056218940333. A count of that size is never constructed; only the root residue and fixed-precision recursion are needed.

## 4. Full exact replay

```js
const K=16384,prec=K+2,M=1n<<BigInt(prec),mask=M-1n;
const red=x=>x&mask;
const N=K+3;
let T=3n,V=0n;
for(let a=2;a<=N;a++){V=red(T*V+1n);T=red(T*T+2n);}
let Y=red(1n+(T-1n)*V),step=red(T*T),x=Y,shift=0n;
for(let i=0;i<K-1;i++){
  if((x>>BigInt(i+3))&1n){x=red(x*step);shift|=1n<<BigInt(i);}
  step=red(step*step);
}
if(x!==1n)throw Error("root");
const R=(BigInt(N)+2n*shift)&((1n<<BigInt(K))-1n);
const v2=x=>x===0n?Infinity:(x&-x).toString(2).length-1;
if(R.toString(2).length!==K || R.toString().length!==4932 ||
   (R>>BigInt(K-64)).toString(16)!=="ad39fff98328ae79" ||
   (R&((1n<<64n)-1n)).toString(16)!=="54a12483c0c1f919" ||
   (R&((1n<<79n)-1n))!==189140565183262762334489n)
  throw Error("phase");
let max=0,at=0;T=3n;V=0n;
for(let a=2;a<=N;a++){
  V=red(T*V+1n);T=red(T*T+2n);
  let w=v2(V),u=a%2?1+v2(BigInt(a)-R):0;
  if(w!==u || (a%2&&u>=a+3))throw Error("early exception "+a);
  if(w>max){max=w;at=a;}
}
const star=R-(1n<<BigInt(K-1));
if(max!==15||at!==14617||star<=BigInt(K)||v2(star-R)!==K-1)
  throw Error("record");
console.log({K,N,max,at,rootDigits:R.toString().length,
             rootPrefix:R.toString().slice(0,25),
             recordPrefix:star.toString().slice(0,25)});
```

## Three archival transfers

- [March S76 Sierpiński tournament fractal analysis](https://github.com/eliottcassidy2000/math/commit/09bb9668ec1833f122a2ab02d68c8b686f20f6d1) distinguishes information growth per rung from raw counts. Here the potential exceptions are sparser than any power law, with log-star counting rather than an ordinary fractal dimension. The historical analogy does not imply the root's digit law.
- [December Recamán absolute landing gate](https://github.com/eliottcassidy2000/math/commit/6b0cec6f284581c6c53c7fde00a760837f24a4cf) distinguishes a finite unseen set from actual all-time exclusion. Here the first candidate after a finite phase certificate has an absolute exponent lower bound, not merely a tested endpoint; its future occurrence still needs a proof.
- [March S20l Gray-code tournament traversal](https://github.com/eliottcassidy2000/math/commit/fff54300820cabc790265bf4cdfa12ee598471d4) keeps a genuine local bit move with marked history. Here gamma^(2^i) toggles a single required precision bit, not an arbitrary relabeling of the root. This is the computational reason the phase can be recovered at one fixed precision.

No claim that rho is generic, random, normal or has bounded zero runs is made. Infinitely many possible exceptionally long zero runs in its 2-adic expansion remain a distinct question.
