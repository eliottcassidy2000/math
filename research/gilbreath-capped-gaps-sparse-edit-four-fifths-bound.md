# A capped-gap discriminant bound for sparsely edited prime blocks

Suppose actual consecutive-prime blocks of fixed width b have endpoints
```
F(j)=A+Sj+D binom(j,2)+c_j,       j=0,...,K,
```
where D is nonzero and even, c_j is in a fixed finite integer alphabet E, and every intervening prime gap is at most G, with G<=sqrt(A). Write s for the number of changes of c_j. Then unconditionally,
```
K = O_(b,E,epsilon)( min{ G, (AG)^(1/5) (s+1)^(4/5) A^epsilon } ).
```
This is an alternative to the [short-interval sparse-edit bound](https://github.com/eliottcassidy2000/abstract-structures/blob/11512e65724bc85377a4ffb1e927a21a1e86b07f/abstract-concepts/gilbreath-unconditional-sparse-edit-height-bound.md); take the better bound. For bounded s and G=A^alpha with 1/4<alpha<13/48 it improves both the elementary G bound and the short-interval exponent 61/240. It uses a cap on the actual gaps, not a conclusion that such caps hold for arbitrary primes.

## Why the cap contributes an extra inverse length

The observed block totals are S+jD+c_(j+1)−c_j and lie in [1,bG]. Comparing just the first and last block gives
```
|S| <<_(b,E) G,      |D|(K−1) <<_(b,E) G.
```
The integrality of D gives K<<G. The shifted discriminants Delta_c=(2S−D)^2−8D(A+c) have absolute value O_(b,E)(G²+AG/K)=O_(b,E)(AG/K), since G<=sqrt(A) and K<<G. Treat K<=1 separately.

For each nonsquare Delta_c, use the nonprincipal quadratic character of its squarefree part, with modulus augmented by a power of 2 if necessary to reach A^(1/10). Its modulus remains O_(b,E)(AG/K) since AG/K is at least a constant times A. [Pollack, Theorem 1.3](https://arxiv.org/pdf/1508.05035) supplies at least (log m)^2 character-positive primes up to m^(1/4+eta). For large A this exceeds the number of prime divisors of 2D Delta_c, namely O_(b,E)(log A), so one such p_c divides neither 2D nor Delta_c and is a genuine root modulus for the level c. Choose eta small enough that p_c << (AG/K)^(1/4) A^epsilon and p_c<A/2. Every endpoint is at least A+min E, so a root mod p_c cannot itself be the prime p_c. Hence each constant nonsquare-offset run has fewer than p_c consecutive indices. Square-discriminant offsets cost only O_E(1) indices in total by [direct factorization](https://github.com/eliottcassidy2000/math/blob/3b096edb9079f77332d4a29585776e9c986c15bf/research/gilbreath-reducible-offsets-absolute-prime-budget.md). Summing over at most s+1 runs gives
```
K <<_(b,E,epsilon) (s+1)(AG/K)^(1/4) A^epsilon + O_E(1).
```
Rearrange and renormalize epsilon. This only constrains the quadratic block model; it does not prove such a model for a hypothetical Gilbreath failure.
