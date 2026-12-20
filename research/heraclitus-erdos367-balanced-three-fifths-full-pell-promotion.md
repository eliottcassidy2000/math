# Full-residual promotion and a free second clock balance log^(3/5) on both cubic sites

Combining [Shannon's log^(3/2) promotion](https://github.com/eliottcassidy2000/math/blob/a057170cb03f88f9c6cbcae6e298490dfb5a3ec4/research/shannon-erdos367-cubic-full-residual-iterated-log-three-halves.md) with the [two-site marked clocks](https://github.com/eliottcassidy2000/math/blob/71f287849a68dc685c37cc4352ef3ceba74e1867/research/heraclitus-erdos367-balanced-cubic-log-gain-two-residual-clocks.md) gives infinitely many actual consecutive pairs with
```
B₃(N)   ≫ N^(3/4)(log N)^(3/5),
B₃(N+1) ≫ N^(3/4)(log N)^(3/5).
```
More generally the same construction achieves first- and second-site log exponents (3(1−v)/2,v), for any fixed 0<v<1. This improves the earlier balanced pair of half-log powers without claiming a simultaneous 3/2 gain or an upper bound.

Take the unbounded even indices s of Shannon's iteration, beginning at 2, with R=R(s) the whole-residual promotion multiplier. Set b=sR. His budget gives X_s R ≫ b^(3/2) on the promoted support. Crucially b is always coprime to 5 and 19. In the quadratic residue algebras for a=2+sqrt(3), a has order 3 at 5 and order 5 at 19. For example a³=(26,15) and a⁵=(362,209), so the two stated powers equal 1 in the respective algebras, and a≠1. A prime whose order is odd can never divide any X_s, because that would require a^(2s)=−1. Neither prime therefore enters R(s), and the optional multiplier 3 in Shannon's reset preserves the exclusion.

Use t=1+b u with u a positive odd integer. The same odd LTE as in the cited full-residual proof keeps the entire promoted product X_s R as a divisor of B₃(N_t), multiplying Y_t³ since those primes remain absent from Y_t. To mark the second residual at 19, solve
```
2b u+3 ≡ 0 mod 5·19^j.
```
The coefficient 2b is a unit modulo this odd modulus. An odd positive representative exists with u≤10·19^j. The expression on the left is 2t+1, so the second site's order-5 clock gives v₁₉(W_(t+1))≥j+1. The same odd residual order excludes 19 from V_t. For j≥2 this hence multiplies V_t³ by at least 19^j in B₃(N_t+1). As a check the smallest initial b is 98 (s=2,R=49); at depth j=2 the least odd choice is u=617, giving 2b u+3=120935 = 1805·67.

Choose j so that 19^j is comparable to b^θ for any fixed θ>0. Then log N_t=O(t)=O(b^(1+θ)); the two gains are at least constant times b^(3/2) and b^θ. This yields exponents (3/(2(1+θ)),θ/(1+θ)). Taking θ=3/2 balances them at 3/5. The underlying base factors each grow like N_t^(1/4), and t is unbounded because t>b. The argument needs no uniform randomness of Pell divisors, no coprimality guessed from samples, and no search at the scale of the enormous consecutive pairs.

```js
const b=98n,m=5n*19n**2n;
let u=1n;while((2n*b*u+3n)%m)u+=2n;
if(u>2n*m)throw Error('odd phase');
console.log(String(u),String((2n*b*u+3n)/m));
```
