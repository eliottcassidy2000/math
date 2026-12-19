# Erdős 935: a logarithmic dyadic-base fence on the prime-index rail

Write (1+√2)^i=q_i+P_i√2 and sf for the odd-valuation squarefree kernel. On the [residual twice-prime rail](https://github.com/eliottcassidy2000/math/blob/2156e88ea67698a925a8a25736e4170dfab64d17/research/littlewood-erdos935-twice-prime-kernel-remaining-pell-rail.md) the start is n=4P_(2j)^2, and the unresolved kernel test is sf(q_(4j)) prime. If j=dℓ with d a power of two and ℓ an odd prime, then every surviving index satisfies
```
d ≥ c log j
```
for an effective absolute c>0. Consequently its prime-odd-part count is **O(Y/(log Y)^2)** for j≤Y, improving the O(Y/log Y) contribution of that rail in the [prior all-but-prime-index bound](https://github.com/eliottcassidy2000/math/blob/a5ef4d7257b99e256e1a4eb072d1ff58aff7b0db/research/erdos935-pell-index-dyadic-prime-almost-all-survivors.md). Combined with that work's composite-odd-part bound, the entire residual set is
```
O(Y / ((log Y)^(43/40) (log log Y)^(1/8))).
```
This is a count of possible residual indices, not a finiteness or #935 resolution.

## Separate the collision and fixed-twist cases

Put v=q_(4d) and F_ℓ(X)=T_ℓ(X)/X. Then q_(4j)=vF_ℓ(v). The gcd of the two factors divides ℓ by evaluation at X=0. The [Pell square theorem used in the earlier reduction](https://www.impan.pl/shop/publication/transaction/download/product/83482#page=2) gives v>1 nonsquare.

If ℓ divides v, then ℓ≤v<exp(Cd), hence log j=log d+log ℓ≪d. This needs no estimate on the moving exponent order.

Otherwise the two factors are coprime. A prime squarefree kernel for the product forces sf(v)=p prime and F_ℓ(v) square. It also forces v_p(q_(4j))=v_p(v): **a coprime prime multiplier cannot create the high odd valuation needed for a near-saturation example**. The twist p is now fixed by the named dyadic base, with log p≤log v≪d.

Use
```
8 q_j^4 − 8(−1)^j q_j^2 + 1 = p t^2.
```
Both choices of the quartic have no repeated root: its derivative can vanish only at X=0, where the value is 1, or at X²=(−1)^j/2, where the value is −1. Apply [Bérczes–Evertse–Győry, Theorem 2.2](https://arxiv.org/pdf/1301.7168#page=4) over Q with only the infinite place. Because the polynomial degree and coefficients are fixed, its bound is log q_j≪max(8,p)^(50·4^4). On the other hand log q_j is bounded below by a positive constant times j for j≥2. Taking another logarithm gives log j≪1+log p≪d. This completes the fence in both cases.

A supplementary local test in the coprime case: reducing the square F_ℓ(v) at any prime r|v gives (−1)^((ℓ−1)/2)ℓ. All such r are 1 mod 16d by the [existing order calculation](https://github.com/eliottcassidy2000/math/blob/2156e88ea67698a925a8a25736e4170dfab64d17/research/littlewood-erdos935-twice-prime-kernel-remaining-pell-rail.md), so ℓ must be a quadratic residue at **every** r|v, not merely have Jacobi symbol +1 against v. This local filter is not needed for the claimed saving.

## Counting

On J≤j<2J, dyadic d beyond √J contribute O(√J) by counting all integer multipliers in each interval of length at most 2J/d. For c log J≤d≤√J the prime-counting bound is O(J/(d log J)). The sum of 1/d over dyadic d≥c log J is O(1/log J), yielding O(J/(log J)^2). Dyadically sum over J. The pure powers of two contribute O(log Y), and the composite odd parts are covered by the prior sieve with its smaller power 43/40 and log-log factor.

The [dyadic squareclass atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/dominant-monomial-squareclasses/README.md) distinguishes what is retained by one named base from what still needs a global height bound. Here the named base fixes the complete twist and its valuation in the coprime case. It does not prove that any of the remaining dyadic-base values actually have a prime kernel of valuation at least three.
