# Erdős 935(iii): a separate odd-cubic prime packet in every triple

**Proved, unconditional exclusion for a restricted family.** Start with the [powerful-part transfer](https://github.com/eliottcassidy2000/abstract-structures/blob/0b2f7ecd2ac50acdbb278cc7212179812eceb5ae/abstract-concepts/powerful-parts-before-after-block-product.md) and [Littlewood's bounded-support cubic obstruction](https://github.com/eliottcassidy2000/math/blob/1e9e2a70c00b06fcebb25e417444c84377d38b48/research/littlewood-erdos-367-935-bounded-cubic-support.md). The new bounds depend on the actual height and force distinct witnesses in disjoint triples.

Let k≥3, P=∏_{0≤i<k}(n+i), B the powerful-part function, and suppose B(P)/P≥1/Y, Y≥1. For each consecutive triple J in the block, let T_J be the product of primes p>k−1 appearing in that triple to an odd power at least three. Write G_k=∏_{p≤k−1}p and A=12^(212·3⁴). Then
```
T_J ≥ (log n / A)^(1/4050) / (G_k Y).
```
In particular, for fixed k and fixed Y and all sufficiently large n, **every consecutive triple** contains a prime p≫log log n appearing to an odd exponent at least three in the full block. Choosing disjoint triples forces at least floor(k/3) *distinct* such primes. Their combined odd-cubic prime product is at least `((log n / A)^(1/4050)/(G_k Y))^floor(k/3)` (interpreting this as a lower bound for the product of all such large-support primes, not for the product of an arbitrary choice of one per triple).

## Fixed polynomial, moving coefficient

For the triple starting at u, write u(u+1)(u+2)=D v², D squarefree. Apply [Bérczes–Evertse–Győry, Theorem 2.2](https://arxiv.org/pdf/1301.7168#page=4) over Q with only the infinite place, to f(X)=X(X+1)(X+2) and b=D. The polynomial has three simple roots. The logarithmic parameter is log max(3,D), since the largest coefficient of the fixed polynomial is 3. Thus
```
log u ≤ A max(3,D)^4050.
```
One can instead use the centered fixed polynomial X³−X, replacing u by u+1. This gives exactly log(u+1) ≤ A D^4050, with no max or factor of 3. Keeping D on the right as b, rather than using a Weierstrass model whose coefficient is D², avoids doubling the exponent in the same height theorem.

Every p>k−1 hits at most one site in the full block. Such a p entering D at valuation one therefore contributes to the singleton product P/B(P)≤Y. The remaining p>k−1 in D are exactly those in T_J. Primes at most k−1 contribute at most G_k. Hence D≤G_k Y T_J. Disjoint triples cannot share a prime >k−1, giving the product bound. For the largest-prime assertion, the elementary Chebyshev estimate ∑_{p≤L} log p ≪ L gives log T_J≪max(p|T_J), whereas the displayed bound gives log T_J≥(log log n)/4050−O_{k,Y}(1).

## What this leaves open

A common large prime cannot witness two disjoint triples. The conclusion is stronger than one unbounded prime anywhere in the block, yet the forced mass grows only as a power of log n, nowhere near contradicting the room in the product. The two-entry Pell family is outside the argument: a quadratic does not meet the degree-three requirement. This does not establish the full limit or either pointwise upper bound.
