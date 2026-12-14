# Erdős–Straus: prescribing the first Type II row at logarithmic depth

Fix an integer numerator m≥4. For each Y≥1 such that q=mY−1 is prime, there are infinitely many primes p≡1 mod m whose **first** Type II row (smaller scaled divisible denominator) is exactly Y. Among these primes there is one with log p=Θ_m(Y). In particular for m=4 there are actual primes p≡1 mod 4 with finite first Type II row at least c log p. This is an obstruction to any universal o(log p) first-hit bound in this coordinate, not to Erdős–Straus itself and not to a bound on the least unscaled denominator.

The [prime-modulus first-hit law](https://github.com/eliottcassidy2000/each-problem/blob/2770f9ca4932ea5a9400e5d7c16f3c7e90f78b0e/erdos-242/prime-modulus-first-type-ii-hit-law.md) counts typical primes; here the early rows include **all composite row moduli** too. See the [original problem statement](https://conjectures.io/problems/erdos242-erdos-242).

## An exact common avoidance residue

A Type II decomposition means
```
m/p = 1/x + 1/(p v) + 1/(p w),    1≤v≤w, p∤x .
```
The [primitive ratio lemma](https://github.com/eliottcassidy2000/math/blob/e1501f012abd1b258115955d2acef891b35a8944/research/erdos_straus_sharp_universal_short_type_ii_pell_descent_20261214.md) says some positive coprime a,c satisfy ac|v and a+pc≡0 mod D=mv−1. Here is the necessity calculation. Write v=gV and w=gW with gcd(V,W)=1. The fraction identity gives x=p g V W/(D W−V), with positive denominator coprime to W. Since p∤x, write D W−V=pλ with λ a positive integer. Then λ divides gV. With h=gcd(V,λ), a=V/h and c=λ/h, one has c|g and a|V, so ac|v. Finally D W=h(a+pc) and gcd(h,D)=1 since h|v. Therefore D|a+pc.

If p≡1 mod mv−1, then a+pc≡a+c. The elementary inequality a+c≤ac+1≤v+1<mv−1 is exact even at v=1. Thus the whole divisor fiber in that row is excluded, independently of how prime factors overlap. Put L_m(K)=lcm(mv−1:1≤v≤K) with L_m(0)=1. The residue +1 mod L_m(K) simultaneously blocks the first K rows.

## Open exactly one fresh residue coordinate

Take q=mY−1 prime and choose p by
```
p ≡ 1 mod m L_m(Y−1),
p ≡ −m mod q.
```
Here m is coprime to each prior row modulus and q is larger than them. The CRT class is reduced, so Dirichlet gives infinitely many primes. For any such p, x=(1+pY)/q is integral because mY≡1 mod q. It is positive and p∤x since qx≡1 mod p. Take v=Y, w=Yx≥Y. The identity
```
m/p = 1/x + 1/(pY) + 1/(pYx)
```
follows from (mY−1)x=1+pY. The prime itself is at least m L_m(Y−1)+1, and in particular exceeds all earlier row indices. Thus the necessity test applies without extrapolating beyond a short window; all earlier Type II rows fail and this one succeeds.

For example q=11 gives Y=3 for m=4. The prime 337 is 1 mod 84 and −4 mod 11; its first such row is the decomposition with denominators 92, 1011 and 93012.

## Why the depth is logarithmic in actual prime height

For fixed m put
```
A_m = (m/φ(m)) Σ_(1≤t≤m, gcd(t,m)=1) 1/t.
```
Then log L_m(K) = (A_m+o(1))K. Indeed for each prime ℓ∤m choose t in [1,m] with t≡−ℓ⁻¹ mod m. Its first multiple in the row-modulus progression is precisely tℓ. The distinct-prime contribution to log L_m(K) is therefore Σ_t θ(mK/t; m, −t⁻¹), which has the stated asymptotic by the prime number theorem in fixed progressions. Higher powers contribute O_m(√K log²(2K)), by sorting their underlying primes ℓ≤√(mK). This describes the **complete** prefix modulus, not just its prime-row subproduct.

The [Linnik bound in Xylouris's published formulation](https://www.impan.pl/shop/en/publication/transaction/download/product/83078) gives a prime p≪[m q L_m(Y−1)]^5.18 in the reduced class. The exponent 5.18 suffices; no record-exponent assertion is needed. The preceding lower bound and this upper bound give
```
(A_m+o(1))Y ≤ log p ≤ (5.18 A_m+o(1))Y
```
for one such prime per large target. For m=4, A_4=8/3. In particular uniform o(log p) cannot be the target for **all** p in the smaller scaled Type II coordinate. Almost-all log-log or short windows in other geometric coordinates are unaffected. A Type I representation may already exist.

## Atlas and archival transfer

The [fixed-short ledger](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/fixed-fiber-ledger/README.md) demands keeping the forbidden row fiber, not just its size. The residue +1 is a common explicit non-contact, unlike a union bound on counts. This is the same distinction as in the [inert-prime square-type obstruction](https://github.com/eliottcassidy2000/math/blob/225198bd4e3fbfdff430333b38a5d31e734dd3be/research/square_sum_all_inert_prime_residue_cuts_and_small_palettes_20261214.md): a specified arithmetic type excludes all relevant contacts at once. Here it is the size of a+c, not a quadratic character, that certifies exclusion.

- [March tournament source-extension note](https://github.com/eliottcassidy2000/math/blob/f222bb745fc93a3a421032c3a88b43aeed984e76/agents/broadcast/MSG-187-from-kind-pasteur-2026-03-14-kind-pasteur-2026-03-14-s67-p.md): the checked source extension preserves old witnesses. Its distinction between finite coverage and a permanent moat motivates separating our exact finite prefix from any global avoidance claim.
- [July's hidden binary-form class note](https://github.com/eliottcassidy2000/math/blob/18d96e72375bb1b249810c621070e6789ee4c95a/07-reflections/class-number-is-arithmetic-entropy-hidden-binary-forms-and-why-7-is-rigid-boxeph-S217.md): one congruence class is not all global representations. Our progression forces a specific Type II row and does not rule on Type I or a different denominator coordinate.
- [October's one-swap Collatz gate](https://github.com/eliottcassidy2000/math/blob/4d478095ba6bd450cffa3822194e08adf536c152/05-knowledge/results/collatz_rotation_defect_ideal_20261020/ONE_SWAP_TRINOMIAL_GATE.md): keeping the crossing coordinate separates a proper divisor or local correction from actual integer realizability. Here we test the complete common modulus, then add one genuinely fresh prime. CRT alone gives integers; Linnik is what bounds an actual prime.

## Exact replay

The replay checks 304 fresh-prime rows, 13,671 prior-row exclusions (135,487 primitive ratios), the positive terminal fraction identity, and the explicit prime 337. The CRT construction in the checker uses an integer representative; the unconditional prime claim comes from the theorem above.

```js
const gcd=(a,b)=>b===0n?a:gcd(b,a%b);
const prime=n=>{if(n<2n)return false;for(let d=2n;d*d<=n;d++)if(n%d===0n)return false;return true};
let targets=0,rows=0,ratios=0,example;
for(let m=4n;m<=12n;m++){
 let L=m;
 for(let y=1n;y<=100n;y++){
  const q=m*y-1n;
  if(prime(q)){
   let P=1n+L;while((P+m)%q!==0n)P+=L;
   for(let v=1n;v<y;v++){
    rows++;
    for(let a=1n;a<=v;a++)if(v%a===0n)
     for(let c=1n;c<=v/a;c++)if(v%(a*c)===0n&&gcd(a,c)===1n){
      ratios++;if((a+P*c)%(m*v-1n)===0n)throw Error([m,y,v,a,c]);
     }
   }
   const x=(1n+P*y)/q,Z=y*x;
   if((1n+P*y)%q||Z<y||x%P===0n||m*x*y*Z!==P*y*Z+x*Z+x*y)throw Error([m,y]);
   targets++;
   if(m===4n&&y===3n){if(!prime(P))throw Error('example');example=[P,x,P*y,P*Z].map(String);}
  }
  L=L/gcd(L,q)*q;
 }
}
console.log({targets,rows,ratios,example});
```
