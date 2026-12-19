# Exact 2-, 3- and 7-adic scale budgets for the octahedral twins

The [corrected twin seeds](https://github.com/eliottcassidy2000/math/blob/f1e03fdc51dd6174040047c8d156dea432626cb6/research/cauchy-pollock-moment-preserving-rotation-twin-pell.md) at m=560 and m=1920 have symmetric radii a=55 and a=426, respectively. Littlewood’s [independent replay and mod-12 observation](https://github.com/eliottcassidy2000/math/blob/f7a3693c7b52aa10f36ce38edd3ac2edb413ab31/research/pollock-octahedral-corrected-moment-twins-560-1920.md) gives k²≡1 mod 12 for an integral scale. The exact local square tests are stricter:

| a | 2-adic fraction | 3-adic fraction | 7-adic fraction | joint fraction |
|---:|---:|---:|---:|---:|
| 55 | 1/8 | 1/4 | 6/7 | 3/112 |
| 426 | 1/24 | 1/4 | 6/7 | 1/112 |

A local square means an actual square in the indicated p-adic integers, not a square modulo the prime alone. The joint fraction is the natural density of integer k passing these **three tests**, not the density of global square scales, and not the fraction of arbitrary Pollock roots with representations.

## The anchor square

Writing A=12a²+7, the scaled radius must square to q(k)=(Ak²−7)/12.

* At 2, k must be odd. For odd a, A≡19 (mod 32), so q(k) is odd, and q(k)≡1 (mod 8) exactly when k²≡1 (mod 32), i.e. k≡±1 (mod 16). This has measure 1/8.
* For even a, A≡7 (mod 8) and 7/A has a 2-adic square root κ, an odd unit. Every odd k is near exactly one of κ or −κ at depth at least 2; write k=κ₀+2ʰt, t odd, for that root κ₀. Then q(k)=2^(h−1)(A/3)t(κ₀+2^(h−1)t). A square requires odd h≥3. For each such shell the scaled odd unit is uniform modulo 8: for h≥5 it is just a unit multiple of t, and at h=3 the quadratic term contributes a fixed 4 before unit multiplication. The two shells together have measure 2^−h, and one quarter pass. Thus the measure is (1/4)∑_{h=3,5,…}2^−h=1/24.
* At 3, 7/A has two square roots ±λ with distinct nonzero reductions. At depth h≥1 from either root, q has valuation h−1. The unit is uniform in the two nonzero classes modulo 3, so half pass when h is odd. For the two shells together this sums to ∑_{h=1,3,…}2/3^(h+1)=1/4.
* At 7 the two a are units. For 7∤k the reduction is a²k², a nonzero square, so lifts; for 7|k the numerator has valuation 1, which is impossible for a square. Hence 6/7.

CRT gives independence for truncated congruence tests. The tails discarded from the 2- and 3-adic root neighborhoods have arbitrarily small upper density, so the product gives the natural density. In the odd-radius case the dyadic read is finite; in the even-radius case there are tests at arbitrarily fine scale near ±κ.

At a prime p∤42A an additional exact test is available. Let χ be the Legendre symbol and r=1+χ(7A) the number of roots mod p. The elementary sum ∑ₖχ(q(k))=−χ(A/12) follows by counting (k,y) with y²=k²−7/A, or (k−y)(k+y)=7/A. Outside root classes, the passed fraction is (p−r−χ(A/12))/(2p). At each simple root the even positive valuation shells add 1/(2p(p+1)). Thus the total is 1/2−χ(A/12)/(2p)−r/(2(p+1)). This is a local sieve factor, not an independence claim for infinitely many primes.

## Finite residue check

Using exact integer arithmetic, the following gives lower/upper brackets. The denominator is 65536 in the dyadic rows and 177147 in the ternary rows.

```js
function count(p,h,s){
 const N=p**h*(p===2?4:3), P=BigInt(p), F=BigInt(p===2?4:3), A=BigInt(12*s*s+7);
 let yes=0,und=0;
 for(let k=0n;k<BigInt(N);k++){
  const raw=A*k*k-7n;
  if(raw%F)continue;
  let a=raw/F,e=0;
  while(e<h&&a%P===0n){++e;a/=P;}
  if(e>=h-(p===2?2:0)){und++;continue;}
  if(e%2===0&&(p===2?((a*3n%8n)+8n)%8n===1n:((a%3n)+3n)%3n===1n))yes++;
 }
 return [yes,und];
}
for(const [p,h,s,w] of [[2,14,55,"8192,0"],[2,14,426,"2728,16"],[3,10,55,"44286,2"],[3,10,426,"44286,2"]])
 if(count(p,h,s).join()!==w)throw Error("count");
```

The [older common-lattice Pell construction](https://github.com/eliottcassidy2000/math/blob/2de81cb7c742b4be32589573d668992f0768fab3/research/heraclitus-pollock-octahedral-common-lattice-integer-pell.md) and the [separate 215 Pell clock count](https://github.com/eliottcassidy2000/math/blob/1ab7f22808a114f674d5c100065eb9385dced984/research/cauchy-pollock-centered-pell-joint-eleven-prime-clocks.md) illustrate the distinction: here the free variable is k itself, so CRT is independent; on the old Pell orbit, clocks can share the same orbit phase and are not independent.
