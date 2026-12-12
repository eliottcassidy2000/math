# The first unshifted heat shell determines the entire sparse tournament mark

The [translated heat inverse](https://github.com/eliottcassidy2000/math/blob/66822edf4b5a9f259ebd70d1fadb794969f79047/05-knowledge/results/ramanujan_sparse_tournament_heat_mark_inverse_20261212.md) left open whether unshifted square-port return values, as a function of critical time, recover the same data. **They do.** In fact the radius and coefficient of the first nonconstant shell alone recover exactly the surviving lattice and the reduced conductor/phase weights from that theorem, with no congruence restriction on the odd conductors. The proof supplements the [inert-prime shell approach](https://github.com/eliottcassidy2000/math/commit/70b8a72985cc6937429bf90c0f5130cb790c3ed8) by avoiding reconstruction of all radial coefficients.

## 1. What the first shell gives

In the same normalized square-port ensemble and fixed phase subsequence, write the unshifted critical return as
```
R(τ)=∑_(x,y∈GZ) exp[−(2π²/3) τ (x²+y²)] H(x,y),
```
where G is the lcm of the growing replacement sizes, and H is the product of fixed-block factors in the translated formula. The constant term is 1. The smallest nonzero radius is G², and its shell consists precisely of (±G,0),(0,±G). The common coefficient H(G,0) is positive. Absolute convergence and the gap to the next shell therefore give
```
R(τ)=1+4H(G,0) exp[−(2π²/3) τ G²]+O(exp[−(4π²/3) τ G²])
```
as τ→∞, with the constant allowed to depend on the fixed ensemble. Hence the unshifted curve knows G and H(G,0). On this axis the coefficient is
```
H(G,0) = ∏_((k,p)) [(2+cos(2πp/k))/3]^(c_(k,p)),
```
with odd k>1, p a unit up to sign, and finitely many nonzero nonnegative integers c_(k,p). Here k=d/gcd(d,G), p=±a G/gcd(d,G) mod k, and c is the sum of the corresponding fixed d·b_d, as in the cited formula. The terms k=1 contribute 1. We now show this **one algebraic number** uniquely determines the integers c. It is not generally equal to the number of blocks.

## 2. A primitive divisor isolates a conductor and a signed phase

Put ρ=2−sqrt(3), α=−ρ, and let ζ=exp(2πip/k). Then
```
(2+cos(2πp/k))/3 = ((1−αζ)(1−αζ^(-1)))/(1−α)².
```
This follows from 1+ρ²=4ρ. The norm of 1−α in Q(sqrt(3)) is 6, so the denominator is a unit at primes of residue characteristic outside {2,3}.

For every odd k≥5 there exists a residue prime of characteristic ℓ≥5 at which α has exact order k. Use the Lehmer pair
```
β=(1+sqrt(3))/sqrt(2),   γ=(1−sqrt(3))/sqrt(2).
```
Both are algebraic integers, roots of X⁴−4X²+1. The pair has (β+γ)²=2, βγ=−1, a non-root-of-unity ratio β/γ=α^(-1), and (β²−γ²)²=12. For k>30, [Bilu–Hanrot–Voutier, Existence of primitive divisors of Lucas and Lehmer numbers, Theorem 1.4](https://www.researchgate.net/profile/Paul_Voutier/publication/2397582_Existence_of_Primitive_Divisors_of_Lucas_and_Lehmer_Numbers/links/559999c308ae99aa62cc6983/Existence-of-Primitive-Divisors-of-Lucas-and-Lehmer-Numbers.pdf) supplies a primitive rational prime of the k-th Lehmer integer: it divides neither 12 nor any earlier Lehmer integer. Since β,γ are units and the odd and even normalizing denominators are units at such a prime, reduction gives order exactly k. Restricting to Q(sqrt(3)) keeps this order. Below 31 the following exact list works (the replay checks primality and nonoccurrence earlier):
```
k     5  7  9  11   13   15  17   19      21    23       25   27     29
ℓ    11 41 17  571  2131 241 67   110771  3361  1542841  499  46817  59
```
Conductor 3 is exceptional for the primitive-prime step and will be removed directly.

Suppose two products agree and subtract their exponent vectors. If some unequal conductor is ≥5, take one such k maximal by divisibility. Choose a nonzero phase coefficient p there, and a residue prime with α of exact order k. Work in the compositum of Q(sqrt(3)) and the cyclotomic field of odd conductor equal to the lcm of all remaining k's. The intersection of these two fields is Q (2 ramifies in the quadratic field and not in an odd cyclotomic field). Thus the cyclotomic Galois action over Q(sqrt(3)) is full; twist the chosen prime so that ζ_k^p reduces to α^(-1). This is possible because k is prime to ℓ, and reduction is injective on k-th roots of unity. At this prime the factor with signed phase ±p has positive valuation, and the other phases at k have zero valuation.

A factor at another conductor k' can have positive valuation only if its root of unity reduces to α or α^(-1), so the prime-to-ℓ part of k' must be k. Therefore k'=kℓ^j is a multiple of k. The divisibility maximality among the unequal terms rules out every such k'≠k. Denominators have zero valuation. The equality of products would now give a single nonzero multiple of a positive valuation, impossible. All unequal conductors ≥5 are excluded. At k=3 there is a single signed phase and its factor equals 1/2, so its integer exponent is unique as well. This proves the multiplicative uniqueness.

## 3. Scope and exact small-prime replay

The conclusion is an exact inverse for the limiting unshifted heat law, not a stable numerical inversion of a measured return. It recovers precisely the translated invariants, so true aliases after growing-block reduction (for example five 9-blocks versus one 45-block behind G=15) remain. If no block family grows it recovers all fixed sizes and multiplicities, not their locations or interior orientation. It recovers a phase-tagged signature on **one** chosen dyadic subsequence; no need to average over phases.

For completeness, because distinct discrete signatures now give distinct real-analytic return curves, they can coincide only on isolated times. There are countably many finite signatures. Thus one generic positive critical time determines the signature in the exact noiseless sense (outside a countable exceptional set). The explicit inverse above uses two first-shell coefficients from the entire curve; it does not specify a universally good particular time or a stable algorithm for extracting them.

```js
const E=[0n,1n], O=[1n,3n] // E_m=L_(2m), O_m=L_(2m+1)
for(let i=2;i<=15;i++){
 E[i]=4n*E[i-1]-E[i-2]
 O[i]=4n*O[i-1]-O[i-2]
}
const ks=[5,7,9,11,13,15,17,19,21,23,25,27,29]
const ps=[11,41,17,571,2131,241,67,110771,3361,1542841,499,46817,59]
const L=k=>k%2?O[(k-1)/2]:E[k/2]
for(let i=0;i<ks.length;i++){
 const k=ks[i],p=BigInt(ps[i])
 for(let d=2n;d*d<=p;d++)if(p%d===0n)throw Error("prime")
 if((12n*L(k))%p!==0n||12n%p===0n)throw Error("divisor")
 for(let j=1;j<k;j++)if(L(j)%p===0n)throw Error("primitive")
}
```
The reusable mechanism is arithmetic rather than geometric: a spectral shell can mix most of the Fourier data, but its first nonzero value is a product in which each primitive conductor can be singled out by a valuation.

## A bounded-input separation estimate

When all candidate reduced conductors divide a known odd D_* and each candidate's total exponent is at most C, distinct signatures give distinct amplitudes A=H(G,0), A'. Each phase factor is (4+ζ+ζ^(-1))/6, and in every real embedding it lies in [1/3,1]. Thus 6^C(A−A') is a nonzero algebraic integer in the real cyclotomic field of conductor D_*. Its norm is a nonzero integer, and the absolute value of every conjugate of A−A' is at most 1. Consequently
```
|A−A'| ≥ 6^(−C [Q(ζ_(D_*))^+ : Q]).
```
With fixed G, D_* and C this gives a finite exact inverse even from an amplitude error smaller than half that bound: enumerate the finitely many reduced signatures and choose the closest. This is only an exponential worst-case separation bound, not efficient or noise-stable inversion at growing conductor or recovery of the first shell from an arbitrary finite time series.
