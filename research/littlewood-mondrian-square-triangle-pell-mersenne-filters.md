# Mersenne filters on the missing square–triangle Pell rung

The [sharp square–hexagon gap and square–triangle bracket](https://github.com/eliottcassidy2000/math/commit/cbf28792cebbc7f5f61b24329985a9e6feeb5e6f) reduces the lower square–triangle constant 1/4 to the numerator 3. For a Gaussian norm a and Eisenstein norm b this means 3a²−16b²=3 (the opposite sign is impossible modulo 16). Write
```
x_n+y_n√3=(2+√3)^n,   a=x_n,   b=3y_n/4.
```
Every positive candidate arises this way by the positive Pell equation. There are new necessary restrictions on its index.

## Dyadic restriction

Since b is integral, n is even. For even n, x_n ≡ (−1)^(n/2) mod 4, by taking powers of 7+4√3. Gaussian norms cannot be 3 mod 4, so 4 divides n. The identity y_(2s)=2x_s y_s, with x_s even of valuation one for s odd and x_s odd for s even, gives v2(y_n)=v2(n)+1 for even n. Eisenstein norms have even valuation at 2. Thus
```
n=2^k m, m odd, with k odd and k≥3.
```

## Mersenne filter on each rail

Suppose p=2^(k+2)−1 is prime, with k odd ≥3. Then p≡7 mod 12, so √3 lies in F_(p²) but not F_p; and p≡7 mod 8, so √2 lies in F_p. The element w=(1+√3)/√2 has norm −1, and w²=2+√3. Therefore
```
(2+√3)^((p+1)/2)=w^(p+1)=−1.
```
As p+1 is a power of two, 2+√3 has multiplicative order exactly 2^(k+2) in F_(p²). Its 2^k-th power is a square root of −1, so p divides x_(2^k). More generally if an odd prime p shares this divisibility (and p≠3), then for every odd m,
```
v_p(x_(2^k m)) = v_p(x_(2^k)) + v_p(m).
```
Indeed, putting z=(2+√3)^(2^k), 2x_(2^k m)=z^(−m)(z^(2m)+1); apply the odd-prime valuation lifting identity to (−z²)^m−1 in the unramified quadratic local field (or its split factor). For p≡3 mod4, an odd base valuation forces p|m if a is to be a Gaussian norm.

| k | primes with checked base valuation one | forced divisor of odd m |
|---:|---:|---:|
| 3 | 31,607 | 18,817 |
| 5 | 127 | 127 |
| 11 | 8,191 | 8,191 |
| 15 | 131,071 | 131,071 |
| 17 | 524,287 | 524,287 |

Here 607 is the additional factor of x₈=18,817, not a Mersenne prime. Valuations are checked by x_(2s)=2x_s²−1 modulo p²; primality of the listed integers can be checked by trial division through their square roots. In particular **no index below 128** can realize numerator 3; k=3 cannot do so below 150,536, and k=5 cannot do so below 4,064. Other rails and the possible existence of an unbounded admissible family are still open. This is a genuine prime test from the period gap, independent of the geometric pentagon and of whether any further Fermat primes exist.

```js
for(const [k,p0] of [[3,31],[3,607],[5,127],[11,8191],[15,131071],[17,524287]]){
 for(let d=2;d*d<=p0;d++)if(p0%d===0)throw Error("not prime");
 const p=BigInt(p0), M=p*p;let x=2n;
 for(let j=0;j<k;j++)x=(2n*x*x-1n)%M;
 if(x===0n||x%p!==0n)throw Error("not valuation one");
 console.log(k,p0,String(x/p));
}
```
