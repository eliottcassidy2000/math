# The self-dual additive–Riesel cover needs seven primes

There is a common infinite progression of **obstinate numbers** (positive odd integers not expressible as a prime plus a nonnegative power of two) and **Riesel numbers** (odd k such that k·2^n−1 is composite for every n≥1), with a special feature: **exactly the same local divisibility test is used on both sides at every exponent**. Within finite odd-prime covers constrained by self-inversion at every test prime, seven tests are necessary and sufficient. The only minimal prime support is
```
3, 5, 17, 257, 65537, 641, 6700417.
```
This is a restricted sharp theorem, not a minimal Riesel number, a minimal obstinate number, or a proof that no further Fermat primes exist.

This extends the archive's [distinct 24-clock Riesel cover](https://github.com/eliottcassidy2000/math/blob/a196f94b405882f82ff5aecc3a862e33f25376f7/05-knowledge/results/harmonic_reader_residual_20261116/WHEELS.md), whose mixed odd/even orders need not satisfy self-inversion. See also [Erdős's additive covering paper](https://www.renyi.hu/~p_erdos/1950-07.pdf) and [Riesel's original congruences, English translation](https://oeis.org/A076337/a076337.pdf).

## Same exponent, same prime

For an odd test prime p and unit k, the divisibility conditions are 2^n=k for k−2^n, and 2^n=k⁻¹ for k·2^n−1. Thus the identical residue test holds if k²=1 mod p. More generally, additive coefficient N and multiplicative coefficient K have identical tests at all selected primes whenever NK=1 modulo their product. Self-duality takes N=K=k.

Put F_j=2^(2^j)+1. If p divides F_j, then the order of 2 modulo p is exactly 2^(j+1). A negative mark k=−1 mod p therefore selects exactly v₂(n)=j; a positive mark k=1 mod p selects n=0 mod 2^(j+1). Put a negative mark at each of the first five Fermat primes (j=0,…,4). Use one factor of F₅ with a negative mark for v₂(n)=5 and the other with a positive mark for 64 | n. This is a partition: exactly one selected prime fires for every n≥0, including n=0 in the last class. Swapping the two signs at F₅ gives the only other minimal marked cover.

Conversely, in any finite self-dual prime cover, test exponents n=2^i for all large i. Some positive-mark prime must have 2-power order, since negative-mark primes can match at most one such i, and 2 never has order one mod an odd prime. Let 2^r be the **least** such positive-mark order. At each n=2^i for i<r no positive-mark prime can fire: an eligible order must divide 2^i. Hence these r exponents require r different negative-mark primes of orders 2,4,…,2^r. In particular the prime of order 2^r with negative sign and the one with positive sign are distinct divisors of F_(r−1). Since F₀,…,F₄ are prime, r≥6. At least r+1≥7 tests are necessary; equality forces the displayed support and signs.

## An explicit common class, with the prime-equality exception removed

Let M=2^64−1, the product of the seven primes. Give +1 to 6700417 and −1 to the other six. Combine those signs with k=7 mod 8. The resulting least positive representative and stride are
```
k = 58,275,595,548,375,613,079 + 147,573,952,589,676,412,920 t,  t≥0.
```
Every selected divisor is proper in k·2^n−1 since k is larger than all seven primes plus one. For the additive side, the only exception to a divisibility certificate would be k=2^n+p for the selected p. If n≥3 this would force k=p mod8, but every selected p is 1,3 or 5 mod8. If n<3, size rules out equality. Thus whenever k−2^n is positive it is not prime. The same signed certificate cannot cover the Brier pair k·2^n±1 in this self-dual class: at n=1 a self-dual prime divisor of either sign must be 3, and the two expressions cannot both vanish modulo 3. That is a restriction on this specific certificate, not on Brier numbers generally.

## Exact tower bridge and its limit

The [linked divergent-tower paper, Theorem 1 and §§1–2](https://github.com/kr1staps237/Automorphism-Towers/blob/main/Divergence.pdf) starts with four prime dihedral factors and introduces affine factors AGL₁(p) in the transition. It also carefully distinguishes the maps of conjugation from the sequence of isomorphism types. Our cover embeds in the same *kind* of affine factor in a precise way: on A=ℤ/M, let D be multiplication by 2, let J be multiplication by k, and quotient A coordinatewise by each prime. Then D has order 64 and J has order 2. The unique covering event at n is that the induced scalars of D^n and J agree on exactly one prime quotient.

But the full affine group A⋊A^× is **complete** here, so this model does not reproduce tower divergence. For a direct proof, translation A is the derived subgroup: the unit group is abelian, and commutation with 2 gives all translations because 2−1=1. Restrict an automorphism to A and remove its unit multiplier by an inner conjugation. It now fixes A and induces the identity on the faithful unit action. Its remaining effect is a cocycle c(u) on units. Comparing the two products 2u=u2 gives c(u)=(u−1)c(2), the cocycle of a translation. The center is trivial: commuting with translations forces unit 1, and commuting with doubling then forces translation 0. The extra semidirect factor in the linked paper, not the finite affine orbit, is what changes the tower.

## What transfers to the symmetric-power paper

The [linked December 19 manuscript, §1.1](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/The-Riemann-hypothesis-for-elliptic-curves-over-Q-and-their-symmetric-powers-December-19-2026/paper.pdf) uses the good-prime Frobenius eigenvalues and their symmetric monomials. There is an exact **sign-forgetting** comparison: negating both Frobenius eigenvalues leaves every even symmetric-power local polynomial unchanged, but generally changes an odd one. For example, over F₅, counting points on y²=x³+x+1 and its quadratic twist y²=x³+4x+3 yields 9 and 3, hence traces −3 and +3. Their local eigenvalue pairs differ by simultaneous sign. Even local symmetric powers lose that sign, just as squaring the self-dual CRT vector loses the signs needed to identify covering classes. Recovering a sign from extra local data is not the manuscript's global Frobenius cancellation estimate, and neither implication transfers to RH or to arbitrary automorphism towers. Its [companion Lean guide](https://github.com/openai/math/blob/main/lean/docs/386.md) says the higher symmetric-power extension is outside that formalization.

## Integer and finite-field checks
```js
const primes=[3n,5n,17n,257n,65537n,641n,6700417n];
const M=primes.reduce((a,p)=>a*p,1n), k=58275595548375613079n;
const isPrime=p=>{for(let q=2n;q*q<=p;q++)if(p%q===0n)return false;return p>1n;};
if(M!==(1n<<64n)-1n||k%8n!==7n||primes.some(p=>!isPrime(p)))throw Error("CRT");
if(primes.some((p,i)=>k%p!==(i===6?1n:p-1n)))throw Error("sign");
for(let n=0n;n<64n;n++){
 const u=1n<<n;
 const a=primes.filter(p=>(k-u)%p===0n),b=primes.filter(p=>(k*u-1n)%p===0n);
 if(a.length!==1||b.length!==1||a[0]!==b[0])throw Error(String(n));
}
function points(a,b){let n=1;for(let x=0;x<5;x++)for(let y=0;y<5;y++)if((y*y-x*x*x-a*x-b)%5===0)n++;return n;}
if(points(1,1)!==9||points(4,3)!==3)throw Error("quadratic twist");
```
