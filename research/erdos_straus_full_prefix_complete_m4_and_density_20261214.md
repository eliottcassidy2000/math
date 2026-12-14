# Exact successful m=4 prefix rows and the size of the composite exception

In the [full +1 Type II prefix construction](https://github.com/eliottcassidy2000/math/blob/3b99c9b7b035eb3e504d85c860bd09127450eb78/research/erdos_straus_exact_logarithmic_first_type_ii_rows_20261214.md), fix Y and hold p≡1 modulo 4·lcm(4v−1 : v<Y). By [Lagrange's complete m=4 classification](https://github.com/eliottcassidy2000/math/blob/0191ca1f7f286796a9986468f8137414cb89bddb/research/erdos_straus_composite_first_type_ii_prefix_compatibility_20261214.md#addendum-complete-classification-for-m4-in-the-1-prefix-class), the successful terminal moduli (D=4Y-1) are precisely:
1. a prime; or
2. (3q) for a prime q≡1 mod 4 such that (Y=(3q+1)/4) has a prime divisor congruent to 2 modulo 3.

The same classification was reached here independently by the quantitative divisor bound below and [Weil's mod-3 obstruction](https://github.com/eliottcassidy2000/math/blob/dec91911977d43dc506cf1b662a5345b02e6a0c0/research/erdos_straus_fresh_even_powers_quadratic_character_20261214.md). The exact fresh-exponent bound for every numerator when the fresh prime exceeds it was also [proved independently by Weil](https://github.com/eliottcassidy2000/math/blob/366457645e503a59fee2e687e96d24e26c2cec73/research/erdos_straus_full_cofactor_overlap_excludes_large_prime_cubes_20261214.md). The new counting result is the **asymptotic count**: incompatible composite candidates (3q) with (q≤X) number O(X/(log X)^(3/2)). Thus the number of attainable terminal indices through K is
```
(8/3+o(1)) K/log K.
```
This counts the success of this particular prefix construction, not the probability of hits as p varies, and not a proof of [Erdős–Straus](https://conjectures.io/problems/erdos242-erdos-242).

## 1. Exact exclusion of every fresh cube at q>m

For general m≥4 let D=mY−1, L=lcm(mv−1:v<Y), and g=gcd(D,L). Lagrange's criterion is existence of coprime a,c>0 with ac|Y and g|a+c. If D has no fresh prime power, g=D and a+c≤Y+1<D.

Suppose q^e||D is fresh, q>m, e≥3. Write D=sq^e. The smallest positive multiplier placing q^e in the row progression −1 mod m is ≤m−1; freshness makes it exactly s. The full s divides L: its least multiple placing it in that progression is ≤ms<D. Also q^(e−1) divides L, since its corresponding multiple is ≤m q^(e−1)<D. Consequently **h=sq^(e−1) divides g**; retaining the entire small cofactor, not just the fresh-prime predecessor, sharpens the divisor estimate.

Take a≤c, put f=Y/c, and note a|f and c≥h/2. Then
```
f ≤ 2Y/h = 2q/m + 2/(m h),        h | m a f + 1
```
because m f(a+c)=m af+mY and mY=D+1. The number 2q/m is not an integer (q>m is prime); its distance to the next integer is at least 1/m, while 2/(mh)<1/m. Hence f≤floor(2q/m). If m≥5, we get 0<m af+1≤4q²/m+1<q²≤h, a contradiction. For m=4 the oddness of q gives f≤(q−1)/2 and 4af+1≤(q−1)²+1<q²≤h. This excludes e≥3 for every such q, with **no large-q exceptions**. It makes no assertion about the finitely many possible small bases q≤m for general m.

For m=4 the multiplier s is 1 or 3. When q=3, D=3^e≡3 mod4 forces e odd, and e>1 requires g to retain 3. When q>3 and e is even the fresh case requires D=3q^e and again g retains 3. Both have D=3M² with M odd. Then Y=(3M²+1)/4 is odd, not divisible by 3, and any prime ℓ|Y sees −3 as a nonzero square since (3M)²≡−3 mod ℓ. Consequently ℓ≡1 mod3: a square root of −3 yields a nontrivial third root of unity via the quadratic X²+X+1. Hence a+c≡2 mod3 and cannot be a terminal hit in the fixed prefix. This leaves exactly the two stated classes, with the 3q condition given by the criterion g=3.

## 2. Almost every prime 3q candidate works, with a quantitative bound

For q≡1 mod4, incompatibility is exactly that Y=(3q+1)/4 has **no** prime divisor ℓ≡2 mod3. Sieve the integers q≡1 mod4, q≤X, at primes ℓ≥5 up to z. To upper-bound the incompatible prime candidates q>z forbid:
- q≡0 mod ℓ at every such ℓ;
- q≡−3⁻¹ mod ℓ additionally if ℓ≡2 mod3.

The two classes are distinct. With ν(ℓ)=1 or 2, CRT on q=1 mod4 gives the multiplicative local factor ν(d)/d and an error O(ν(d)) at each squarefree d. By the prime number theorem in the two classes mod 3 and partial summation, the Euler product (prod_{5≤\ell≤z}(1-\nu(\ell)/\ell)\asymp(\log z)^{-3/2}); its interval-ratio bound has sieve dimension 3/2. Apply the [upper-bound fundamental lemma](https://www.cambridge.org/core/books/abs/higherdimensional-sieve-method/fundamental-lemma/ADA0817360576D0B04B600E5A64DBE33), for instance with z=X^(1/100), level D₀=X^(1/5), and fixed s=20. The main term is O(X/(log X)^(3/2)); the accumulated CRT error is O(Σ_(d≤D₀)2^ω(d))=O(D₀ log(2D₀)) by the divisor bound, and the omitted small q add at most z. This proves the exceptional upper bound; it does **not** establish a matching lower bound on those prime exceptions.

There are (2+o(1))K/log K prime moduli up to 4K in class 3 mod4, and (2/3+o(1))K/log K candidates 3q with q≡1 mod4. The exceptional bound is negligible for the second class and proves the total. The leading constant 8/3 is also the leading coefficient of the logarithm of the full m=4 prefix lcm in the [first-row proof](https://github.com/eliottcassidy2000/math/blob/3b99c9b7b035eb3e504d85c860bd09127450eb78/research/erdos_straus_exact_logarithmic_first_type_ii_rows_20261214.md). This is because the first occurrences of primes in the two residue classes appear at q or 3q respectively; it is not an equality of a count with an unweighted modulus size.

## Archive and scope

- [May Lucas summand graph](https://github.com/eliottcassidy2000/math/blob/e992a76d60dac6308eecc55ff4983922f50751b4/07-reflections/lucas-summand-graph-zeckendorf-geometry.md) supplies the Fibonacci summand identity in [Ramanujan's m=5 square lane](https://github.com/eliottcassidy2000/math/blob/b53f010165dab73c2013785c31adc3a114c2a668/research/ramanujan_erdos_straus_fresh_squares_lucas_and_mod3_obstruction_20261214.md). The numeral-four obstruction cannot be carried over: its cofactor 3 and residue progression are doing the work.
- [July signed Rédei read](https://github.com/eliottcassidy2000/math/blob/e4c2396cd1810f83b4c12fcf9b363ae7797a4494/01-canon/theorems/THM-1966-signed-redei-count-independent-invariant-n7.md) verifies a sign-sensitive observable not recoverable from the coarser profile. Here the prime-factor character is likewise extra information beyond freshness of q, as the incompatible 3·17 row illustrates.
- [October guarded divisor composition](https://github.com/eliottcassidy2000/math/blob/ae7c073e864d05be74fed85ba0a2bc164e026a6d/05-knowledge/results/session83_aliquot_divisor_grammar_20261028/CARRIER_AND_144_BRIDGE.md) makes the support guard explicit; here all of the cofactor s, coprime to q and already present in the prefix, must remain in the divisor bound. Dropping it leaves artificial small-exponent ambiguity.

## Exact finite replay

All first 20,000 rows were checked by determining the prefix gcd from its accumulated prime-power exponents and enumerating the primitive divisor ratios. There were 5,019 successful rows: 3,933 prime moduli and 1,086 composite moduli; none of 56 rows with a fresh higher prime power succeeded. This is not a prime-distribution test; primality of the actual input p realizing a permitted row is supplied by the reduced CRT class and Dirichlet.

```js
function fact(n){
 const out=[];for(let p=2;p*p<=n;p+=(p===2?1:2))if(n%p===0){let k=0;while(n%p===0){n/=p;k++;}out.push([p,k]);}
 if(n>1)out.push([n,1]);return out;
}
function replay(N){
 const old=new Map();let good=0,prime=0,threePrime=0,newPower=0;
 for(let Y=1;Y<=N;Y++){
  const D=4*Y-1,E=fact(D),F=fact(Y);
  let g=1;for(const [q,j] of E)g*=q**Math.min(j,old.get(q)||0);
  if(E.some(([q,j])=>j>=2&&j>(old.get(q)||0)))newPower++;
  const fit=(i,a,c)=>{
   if(i===F.length)return (a+c)%g===0;
   const [p,k]=F[i];if(fit(i+1,a,c))return true;
   for(let j=1,z=p;j<=k;j++,z*=p)if(fit(i+1,a*z,c)||fit(i+1,a,c*z))return true;
   return false;
  };
  const pCase=E.length===1&&E[0][1]===1;
  const cCase=E.length===2&&E[0][0]===3&&E[0][1]===1&&E[1][1]===1&&F.some(([q])=>q%3===2);
  const actual=g<D&&fit(0,1,1);
  if(actual!==Boolean(pCase||cCase))throw Error([Y,D,g,E,F]);
  good+=+actual;prime+=+pCase;threePrime+=+cCase;
  for(const [q,j] of E)old.set(q,Math.max(j,old.get(q)||0));
 }
 return {N,good,prime,threePrime,newPower};
}
console.log(replay(20000));
```
