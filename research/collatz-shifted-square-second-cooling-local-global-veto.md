# The shifted-square Collatz rail has a local-global square veto

For n+1 a square, write n=2^k u²−1 with k≥2 even and u odd. After k odd shortcuts the height is 3^k u²−1; at least three even shortcuts follow, since 3^k u² is an odd square. The [all-odd ascent veto](https://github.com/eliottcassidy2000/math/blob/24380d231969a6aa32833b5a094d9d3692eb228c/research/collatz-all-odd-ascent-double-odd-budget-and-shifted-square-veto.md) says that no raw sum n+y_j is square up to the end of the odd run. Here we test the next two landings.

**First cooling:** every even k≥4 is excluded modulo 8. The first cooling height is divisible by four, while n is 7 mod 8, so the sum is 3 or 7 mod 8. For k=2, writing n=4u²−1 gives n+y=(17u²−3)/2; modulo 3 this is 1 or 0, but modulo 5 it is u²+1. A separate exact check is needed for k=2; no exclusion is asserted here for that special first cooling.

**Second cooling:** a square sum requires
```
(3^k + 2^(k+2))u² − 5 = 4q².
```
The mod-3 test forces 3|u. For k even the coefficient is divisible by 5 and hence 5|q. At mod 25 the coefficient divided by 5 is 2^k(1−k/2) mod 5, by expanding (3/2)^k=(−1+5/2)^k. It follows that k must be 0 or 4 mod 10. In particular the second cooling at k=2 is excluded.

At **k=4** even all prime-power tests are insufficient. The equation reduces to
```
29u² − 5z² = 1,
```
with u odd and 3|u. It has a solution subject to those local restrictions in every p-adic ring, but **no integer solution**.

## Every local test passes

- At 2 take u=5. The resulting z² is 4·181/5, whose odd factor is 1 mod 8 and therefore a 2-adic square.
- At 3 take u=0 and lift z=1 mod 3. This meets the mark 3|u.
- At 5 take z=0 and lift u=2 mod 5.
- At 29 take u=0 and lift z=9 mod 29.
- At any other odd prime, the two sets {29u²} and {1+5z²} have size (p+1)/2 and intersect. The partial derivatives cannot both vanish at a solution, so a solution lifts. The indicated exceptional lifts also have a nonzero partial derivative at the prime in question.

Thus CRT lets these marked solutions pass any finite bank of prime-power tests. It does not turn them into one integral solution.

## Integral veto by a Pell reduction

Put x=29u and alpha=x+z√145. Then x²−145z²=29. By choosing positive signs on x and z and repeatedly multiplying by the inverse of the norm-one unit (12+√145)²=289+24√145, reduce alpha to
```
√29 ≤ alpha < (289+24√145)√29.
```
The reduction preserves integral coordinates and 29|x (24·145 is divisible by 29). It keeps x>0 and z≥0 because the conjugate is 29/alpha. Using √145<13 and √29<6 gives x=(alpha+29/alpha)/2<1806, hence u≤63. For every 1≤u≤63, (29u²−1)/5 is either nonintegral or not a square. This proves the global veto without assuming any restriction on the sign of a prime factor of u.

```js
for(let u=1;u<=63;u++){
 const a=29*u*u-1;if(a%5===0&&Number.isInteger(Math.sqrt(a/5)))throw Error('Pell seed');
}
for(const [p,u,z] of [[3,0,1],[5,2,0],[29,0,9]])
 if((29*u*u-5*z*z-1)%p)throw Error('local base');
```

This classifies a particular shifted-square cooling seam, not the general shared Pell family from the degree-78 join audit. It is a concrete example where repairing a linked local reader cannot by itself settle the named integer point.
