# Erdős #935: a price for every repeated odd prime in the Pell index

Write (1+√2)^i=q_i+P_i√2 and let n=4P_(2j)^2. Then the three consecutive sites are a square, q_(4j), and twice a square. The earlier [prime-kernel first-apparition result](./erdos935-twice-prime-pell-first-apparition-two-indices.md) restricts j to two candidates per dyadic rung. Here the kernel of the center may have **any** number of primes.

Write j=d m with d a power of two and m odd, and put
```
S = {p : v_p(q_(4j)) is odd},
I = {r : v_r(m) is odd}.
```
Then
```
|S △ I| >= 1 + Ω(m),
|S| >= 1 + 2 sum_(ell^e || m) floor(e/2) + 2|S ∩ I|.
```
Here Ω counts multiplicity, and △ is symmetric difference. More precisely, one distinct prime of S △ I is required at each first-divisibility index
```
d, and d ell^i for every ell^e || m and 1 <= i <= e
```
in the sequence Q(u)=q_(4u). A prime at address u is at least 16u+1. In particular even a two-prime center kernel forces m to be squarefree. If the largest odd index prime ℓ occurs to exponent e, all e witnesses at dℓ through dℓ^e belong to S, not to I. In a fixed-fraction outlier with retained fraction at least δ, every one of these witnesses larger than 1/δ must occur to odd valuation at least three in the center.

## Proof

Let beta=3+2√2, and let T_k=(beta^k+beta^(-k))/2, so Q(u)=T_(2u). The [Bennett–Walsh first-apparition theorem](https://personal.math.ubc.ca/~bennett/BW-PAMS.pdf#page=2) says the first positive index at which the squarefree kernel of T_k divides T is exactly k if the kernel exceeds 1. No positive-index T_k is a square in this d=2 Pell equation (Cohn's theorem as cited there). Thus the first positive Q-index at which the kernel of Q(u) divides Q is u.

If p divides some Q(u), write alpha=1+√2 in the residue algebra. Then alpha^(8u)=-1. At an inert p its order divides 2(p+1), whose 2-part is at most 8 because p≡3 or 5 mod 8. But the 2-part of the order must be at least 16. So p splits. If the order is h then 16|h, the first index ρ(p)=h/16, and the full support of p consists of odd multiples of ρ(p). In particular p≡1 mod 16ρ(p). Hence at a fixed dyadic rung d the first common index of a nonempty set of observed primes is the lcm of their individual ρ(p).

Apply this to the squarefree kernels of Q(d) and Q(dℓ^i) at the indicated addresses. At base d the lcm forces rank d. At dℓ^i all ranks divide dℓ^i and have the same 2-part d, and at least one rank carries the whole ℓ^i, i.e. equals the address. Choose one prime at each exact address. Distinct addresses give distinct primes. At u=d or dℓ^i, such a witness p is coprime to u since p>=16u+1.

For u on this list, j/u is odd, so the [existing exact valuation lift](./erdos935-dyadic-projection-with-exact-collision-register.md) works at u too:
```
v_p(Q(j)) = v_p(Q(u)) + v_p(j/u).
```
It follows by applying odd-exponent LTE to alpha^(8u)+1 at the split p-adic embedding. Since v_p(Q(u)) is odd and p does not divide u, p belongs to exactly one of S and I. The count and its expanded form follow. For ℓ the largest odd divisor prime of m, p>=16dℓ^i+1>ℓ prevents membership in I at any of its addresses. Finally, because the two endpoints are square and twice square and any odd prime at the center is coprime to both endpoints, valuation one there cuts the retained fraction by a factor p. This gives the last assertion, without assuming any randomness of divisibility.

## Check and scope

At j=9 the exact replay gives Q(1)=17, Q(3)=17×1153, Q(9)=17×1153×1009×1523089; addresses 1,3,9 are witnessed by 17,1153,1009 respectively. The last one can be checked by divisibility at 9 and nondivisibility at 1 and 3. The lower bound at j=9 is three primes and the actual count is four. At j=15 the theorem requires distinct ranks 1,3,5 even though rank 15 need not be carried by a single prime: first apparition at a composite address may be assembled by lcm. This distinction is essential and also explains why counting all divisors of m as distinct prime demands would be invalid.

This extends the square-left Pell restriction beyond the previously analyzed prime kernel; it neither proves #935 nor upgrades the conditional #367 pointwise estimate. The shared idea with the [square-sum endpoint atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/square-sum-endpoints/README.md) is to save the first address of each witness, not just its presence at the final index.
