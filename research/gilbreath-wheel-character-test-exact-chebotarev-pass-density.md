# Exact density of the equal-ratio wheel's coarse character exceptions

At the [eighth-power transversal primes](gilbreath-width8-perfect-wheel-tilings-chebotarev.md), the full-arm wheel minimum lies between n−2 and n−1, where p−1=8n, for either of two fixed width-eight prefixes: equal filler and scale, or the frozen physical prefix with C=10,K=40. This follows by counting the 17 prefix addresses and dropping the already covered block from the disjoint tiling. A hypothetical n−2-arm cover must be disjoint and avoid the prefix, so the 16 nonzero prefix positions must have two in each character class.

**Conditional on an eighth-power transversal prime, the exact densities of primes passing this necessary character test are 15/4096 for equal filler and scale and 3/1024 for the frozen prefix.** Consequently that test alone proves exact minimum n−1 on respectively 4081/4096 and 1021/1024 of the corresponding transversal primes in natural density. These are densities of the character test, not claims that n−2 is ever attained when it passes.

## Count the eight positions outside the old tile

Use the exponents a,b,c,d of the eighth-power symbols of 2,3,5,7. As in the [tiling density calculation](gilbreath-width8-perfect-wheel-tilings-chebotarev.md), a=2 or 6, b odd, and c,d are the other two odd classes after b and a+b, in either order. These are 16 equally weighted settings. For every additional odd prime involved, its symbol exponent is independent and uniform mod 8 by Kummer theory: valuation at an unramified prime of Q(ζ₈) above it separates that basis coordinate. Chebotarev gives the exact frequency of these finite joint Frobenius conditions. A common sign or rescaling of all prefix positions just rotates the class labels.

For the equal-ratio prefix the eight extra absolute offsets after removing the old tile are
```
60, 58, 57, 55, 54, 52, 51, 49.
```
The three exponents from 60,54,49 are 2a+b+c, a+3b, 2d; they are distinct in all 16 settings. The other five are independent uniform values: each has a different prime in {29,19,11,13,17} available with exponent one. So the chance of placing them in the five remaining classes bijectively is 5!/8^5=15/4096.

For the frozen prefix divide gaps by 10. Outside its old tile the absolute offsets are
```
192, 187, 186, 181, 180, 175, 174, 169.
```
The exponents from 192,180,175 are 6a+b, 2a+2b+c, 2c+d. These are odd and pairwise distinct in exactly eight of the 16 settings. In those settings 169=13² supplies one even class, disjoint from the three fixed classes. The other four offsets are independent uniform values: 187 has 11 (also 17), 186 has 31, 181 is prime, and 174 has 29. Their chance of filling the four remaining classes exactly is 4!/8^4. Multiplying by the half of settings that pass the first check gives 3/1024.

The two short checks on the 16 settings replay directly:
```js
let equal=0,frozen=0;
for(const a of [2,6])for(const b of [1,3,5,7]){
 const R=[1,3,5,7].filter(i=>i!==b&&i!==(a+b)%8);
 for(const [c,d] of [R,[...R].reverse()]){
  if(new Set([2*a+b+c,a+3*b,2*d].map(x=>x%8)).size===3)equal++;
  if(new Set([6*a+b,2*a+2*b+c,2*c+d].map(x=>x%8)).size===3)frozen++;
 }
}
if(String([equal,frozen])!=="16,8")throw Error([equal,frozen]);
```

Since the transversal set itself has density 1/512, multiply by 1/512 for unconditional prime densities. The [quotient-log lift](https://github.com/eliottcassidy2000/math/blob/cf8b02a146f073d978e74254d75750edfa3ebfe5/research/gilbreath-quotient-log-moments-close-two-equal-ratio-wheel-exceptions.md) and [auxiliary-field vetoes](https://github.com/eliottcassidy2000/math/blob/1cdbb3b32e024bd86e37e0dff3ca05dae8c3201c/research/gilbreath-full-continuations-multiplicative-tiling-exact-minimum-helly.md) then provide stronger filters inside this small but positive-density residual. This is only about synthetic wheel admissibility.
