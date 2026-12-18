# Common-square locking on the high-radix Armstrong face

The [CRT valuation simplex](https://github.com/eliottcassidy2000/abstract-structures/blob/393853f8f594724998123901d57e86b899be1943/abstract-concepts/armstrong-two-digit-crt-valuation-simplex.md) describes the full incidence census, while the [two-conic sieve](https://github.com/eliottcassidy2000/math/blob/b84890a80f584f96214e5078ef47d4f271e82d89/research/armstrong-twin-sector-two-dimensional-conic-sieve.md) addresses one marked prime. If several primes are all marked at high radices, a different, exact mechanism appears.

**Statement.** Fix integer shifts 0=h_0<h_1<...<h_(k−1), k≥2, and κ>1/√2. Suppose n+h_i are all prime, two-digit Armstrong in their respective radices b_i≥κ(n+h_i)^(3/4). For all sufficiently large n the units digits are one common c. The leading digits a_i satisfy a_i²−a_0²=h_i and c≡1 mod each a_i. There are finitely many possible positive vectors (a_i). For a given vector, the progression is locally admissible exactly when the a_i have common parity and for every odd prime p dividing their least common multiple, no a_i²≡−1 mod p. Except finitely many small values, a vector failing this test gives no prime pattern. Every locally admissible vector gives an equivalence with simultaneous primality of the explicit quadratics c²+a_i² on that progression, and the marked count with n≤X is O_(h,κ)(√X/(log X)^k). No assertion of a prime asymptotic is made.

**Locking.** Write n_i=a_i b_i+c_i=a_i²+c_i². Then a_i≤n_i/b_i≤κ^(-1)n_i^(1/4), and c_i=√n+O_(h,κ)(1). If c_i≠c_0 then |c_i²−c_0²|≥2√n−O_(h,κ)(1). However the difference is h_i+a_0²−a_i², of absolute value at most κ^(-2)√n+O_(h,κ)(1). The strict condition κ^(-2)<2 rules this out. Finiteness follows from factoring the first difference (a_1−a_0)(a_1+a_0)=h_1. On each vector the inherited Armstrong prime condition is c≡1 mod a_i. Conversely, as c→∞ in the progression, the constructed base b_i=(c²+a_i²−c)/a_i grows like c²/a_i, so it exceeds the stated high-radix cutoff. The underlying digit inequalities hold for c≥2 by the carry calculation.

**Local conditions.** Parity of c must be opposite to the common parity of the a_i; if the a_i are even, c≡1 already enforces this. At an odd prime dividing the least common multiple, c=1 modulo p so the test is exactly the one stated. At any other odd prime all a_i are units; c=0 is allowed and avoids every polynomial root. The standard [upper sieve](https://ford126.web.illinois.edu/sieve2023.pdf) now works in one coordinate: outside primes dividing twice the modulus or any difference h_j−h_i, the k polynomials have 2k disjoint roots at p≡1 mod 4, and none at p≡3 mod 4. This has sieve dimension k. CRT gives the usual product-root discrepancy, so a fixed small-power level yields O(√X/(log X)^k) on the allowed progression. Small polynomial prime values are absorbed into the error.

**Pairs.** For h=4p with p prime, the only positive leading pair is (p−1,p+1), since the even factors a_1±a_0 must be 2 and 2p. An odd obstruction can only be 5: a prime dividing one leading digit reads 1+2²=5 in the other. Therefore for p≡±1 mod 5 the high-radix pair is impossible for large n; all remaining prime p give an admissible pair, not a proved infinite pair. At h=8 the exact family is c²+1 and c²+9 with c≡4 mod 6. Shift 4 has no positive leading pair.

Finite replay: among positive multiples of 4 through 200, the shifts with no locally admissible pair are 4,16,36,44,76,116,124,164,196.
```js
let menu=[];
for(let h=4;h<=200;h+=4){
 let row=[];
 for(let u=1;u*u<h;u++)if(h%u===0){
  const v=h/u;if((u+v)%2)continue;
  const a=(v-u)/2,b=(v+u)/2;
  let bad=[];
  for(let p=3;p<=b;p+=2)if(!Array.from({length:Math.max(0,Math.floor(Math.sqrt(p))-1)},(_,i)=>i+2).some(d=>p%d===0)&&((a%p===0&&(b*b+1)%p===0)||(b%p===0&&(a*a+1)%p===0)))bad.push(p);
  if(a%2===b%2&&!bad.length)row.push([a,b]);
 }
 if(!row.length)menu.push(h);
}
console.log(menu.join(','));

```

This only bounds the multiply marked high-radix subfamily. In particular two-digit Armstrong twin endpoints cannot both be marked in the first place (each odd marked prime is 1 mod 4). It does not give the signed triangle deficit.

## The boundary has a locally admissible adjacent-square rail

The strict radix threshold is intrinsic to the carry geometry. Take a=2k, c=a²/2+1 and a'=1, c'=c+1. Then c≡1 mod a and the second carry congruence is automatic. The two marked integers differ by 4:
```
n = 4k⁴+8k²+1,
n+4 = 4k⁴+8k²+5.
```
In all these examples the larger digit really changes from c to c+1. The first base is b=a³/4+3a/2. It satisfies b>n^(3/4)/√2 for every k≥1: with u=a²≥4, the fourth-power comparison is equivalent to
`u²(u+6)^4−(u²+8u+4)^3 = 12u⁴+160u³+480u²−384u−64>0`.
Its normalized ratio tends to 1/√2 from above, while the other base is eventually larger than the cutoff since its leading digit is 1. In particular the theorem cannot simply replace κ>1/√2 by a non-strict inequality as a statement about all integral carries.

The quartic pair has no local prime obstruction: use k=0 at p=2,3,7, k=1 at p=5, and a root-count bound of eight for p≥11. This is only local admissibility, not an infinitude assertion for simultaneous prime values. Examples k=1,2,3 give prime pairs (13,17), (97,101), (397,401). The boundary therefore exposes a distinct quartic route, even though the strict high-radix interior has only finitely many quadratic rails at each fixed shift.
