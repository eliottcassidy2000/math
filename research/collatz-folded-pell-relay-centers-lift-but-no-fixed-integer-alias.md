# The two folded Pell reflections lift forever, but not on a fixed pair of integer exponents

2026-12-16. This extends the [two-read folded relay](https://github.com/eliottcassidy2000/math/blob/a5e94f4642dcb04c3d2109b3bbff05b830e4d082/research/ramanujan-collatz-pell-two-reflections-and-37643-relay.md). For p=225859 and p=752861 the genuine reflection does **not** disappear when one takes higher p-adic precision. There is one lifted reflection center modulo the unit period at each precision. But any single pair of distinct nonnegative integer exponents eventually separates at either prime.

Use Z=6+√6, U=5+2√6 and R=bar(Z)/Z=(7−2√6)/5. Their X-coordinates squared give the observed B. A reflected equality at precision p^s is furnished by e+e'≡c_s mod d p^(s−1), where U^c_s≡R mod p^s and d is the unit order modulo p. This ensures ZU^e′≡bar(ZU^e), so it gives the same square; the negative reflection is the half-period shift. The exact first lifts are:

```
p        d       c_1     c_2           (U^d)_Y/p mod p
225859    75286   67822    14945543398   17298
752861   752860  581174   357603058294  622555
```

At each prime, U^d has exact first-order return. Binomial expansion gives U^(d p^(s−1))=(1,α p^s) mod p^(s+1) with α a unit. Start from c_s. The ratio R/U^c_s is norm one and differs from 1 by a vector in the pure √6 direction to first order (because p is odd). Thus exactly one of the p choices c_s+i d p^(s−1) gives the next center. This is an inductive proof and does not require extrapolating a numerical table. Any fixed coarser exponent marks compatible with a reflection modulo p and with period prime to p remain compatible by CRT; their compatibility is already tested modulo gcd(d,mark period). The two distinct centers mod 37643 never come together at higher precision.

In contrast, if a fixed integer pair collided at every precision, its squared X-coordinates would agree as integers, hence ZU^e′ would be one of ±ZU^e or ±bar(ZU^e). A direct sign match gives e=e′ since U>1 in the real embedding. A reflected match would require ±U^(e+e′)=R, impossible: every integer Laurent power of U lies in Z[√6], whereas R has denominator 5. Arbitrarily fine aliases with changing witness exponents are not an exact alias of a fixed physical pair.

```js
const md=(x,m)=>(x%m+m)%m;
const mul=(a,b,m)=>[md(a[0]*b[0]+6n*a[1]*b[1],m),md(a[0]*b[1]+a[1]*b[0],m)];
function pw(a,n,m){let y=[1n,0n];for(;n;n>>=1n,a=mul(a,a,m))if(n&1n)y=mul(y,a,m);return y;}
const U=[5n,2n];
for(const [p,d,c,e,A,ds] of [
 [225859n,75286n,67822n,14945543398n,17298n,[2n,37643n]],
 [752861n,752860n,581174n,357603058294n,622555n,[2n,5n,37643n]]
]){
 const m=p*p,z=pw([5n,0n],m-p-1n,m)[0], R=[md(7n*z,m),md(-2n*z,m)];
 if(e%d!==c||pw(U,e,m).join()!==R.join()||pw(U,d,m).join()!==[1n,p*A].join())throw Error("lift");
 if(ds.some(q=>pw(U,d/q,p).join()==="1,0"))throw Error("order");
 if(c%37643n!==(p===225859n?30179n:16529n))throw Error("digit center");
}
```
