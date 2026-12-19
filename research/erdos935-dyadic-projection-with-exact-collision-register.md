# Erdős #935: exact dyadic projection and the collision register

**Scope update.** [Nemenyi's first-apparition reduction](https://github.com/eliottcassidy2000/math/blob/b978a8c90e92ce98d91c0b4b8699b70d2f47c243/research/erdos935-twice-prime-pell-first-apparition-two-indices.md), [independently confirmed by Cauchy](https://github.com/eliottcassidy2000/math/blob/a1a785d78cd40eb8cf834b3a1a6e4494f1466443/research/erdos935-pell-rank-eliminates-composite-odd-index-part.md), is stronger than the elementary count below. Bennett–Walsh excludes nontrivial collision-free lifts and all composite odd parts, leaving each dyadic index and at most one prime lift, named by the base's prime squarefree kernel. The exact valuation identity below remains valid. The extra cases allowed by it alone are not open survivors of the stronger theorem.

Write (1+√2)^i=q_i+P_i√2. On the residual twice-prime rail, j=d·w with d a power of two and w odd, n=4P_(2j)^2, and q_(4j)=p z² for one odd prime p. By the [no-index-lift result](https://github.com/eliottcassidy2000/math/blob/14df092d01c26bbed7d879b8941bd8d89faadf4b/research/littlewood-erdos935-twice-prime-rail-exceptional-initial-depth.md), p does not divide j. The fraction of n(n+1)(n+2) retained by its powerful part is 1/p if v_p(q_(4j))=1 and 1 otherwise.

Let B=q_(4d). For every r|B, the exact lift identity is
```
v_r(q_(4j)) = v_r(B) + v_r(w).
```
Indeed, every r is odd and split, and in either split embedding α^(8d)≡−1 mod r for α=1+√2. Use odd-exponent LTE on (α^(8d))^w+1. Its valuation is that of q_(4j) since the factors 2 and α^(4j) are units. Consequently, if sf denotes the squarefree kernel (odd valuations), then
```
sf(B) = (p if p|B, else 1) × ∏_{r|B, v_r(w) odd} r.
```
There is no common prime between the two factors, by p∤j. This explicitly records which odd multiplier factors can erase a dyadic valuation.

## No collision: one exact representative for an entire dyadic fiber

If gcd(B,w)=1, then B must have squarefree kernel exactly p, since B>1 is not a square by the [companion Pell square theorem used in the rail reduction](https://github.com/eliottcassidy2000/math/blob/2156e88ea67698a925a8a25736e4170dfab64d17/research/littlewood-erdos935-twice-prime-kernel-remaining-pell-rail.md). Its p-adic depth is the same as q_(4j)'s. Therefore replacing j by d preserves the squareclass and the *exact powerful fraction* of the corresponding triple. Conversely d is already in this collision-free family. For any given d only finitely many surviving j can have this fixed p: the curve
```
p z²=8q_j^4−8(−1)^j q_j²+1
```
is a nonsingular genus-one quartic, so Siegel's theorem applies to integral q_j,z. The two parity choices are both nonsingular, and the identity follows by applying q_(2i)=2q_i²−(−1)^i twice. Hence the fixed-positive-fraction finiteness question on the collision-free family is *equivalent* to the one on pure dyadic indices; the latter is not settled here.

## Prime odd part: at most two exceptional multipliers per dyadic level

Let w=ℓ be an odd prime with ℓ|B. Then necessarily sf(B) is ℓ or ℓp. The second case keeps the same p and v_p but the dyadic center is not on the single-kernel rail; it is on a two-kernel rail instead. Therefore **at most two** possible colliding multipliers are implied by the formula alone (the primes of sf(B), if that kernel has at most two factors). In fact the following finer split is forced:

* If sf(B)=ℓ, then p is new, not a divisor of B. Its order for α modulo p has 2-part 16d, and the odd part is exactly ℓ (otherwise it already divides B); thus p≡1 mod 16dℓ.
* If sf(B)=ℓp, then ℓ is one of the two fixed prime factors of the named base kernel, and v_p(q_(4j))=v_p(B). Both choices can contribute at most one index each, irrespective of primality or depth of any quotient factor.

It follows that the *entire colliding prime-odd-part branch* has at most 2(1+floor(log₂Y)) candidate indices j≤Y, hence O(log log X) actual starts n≤X. This applies specifically to prime odd parts; it does not supersede the [composite odd-part sieve](https://github.com/eliottcassidy2000/math/blob/a5ef4d7257b99e256e1a4eb072d1ff58aff7b0db/research/erdos935-pell-index-dyadic-prime-almost-all-survivors.md). The branch is a sparse list, not an exclusion.

The lift identity was replayed with exact integers at 3,573 marked (j,d,r) through j=1,024 for fifteen test primes; 85 tests actually increase the valuation. The proof does not depend on the scan.
