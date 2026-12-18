# Exponentially large positional-moment fibers with two incompatible prime marks

The [fixed-base Prouhet hole](https://github.com/eliottcassidy2000/math/commit/d3eb072e4e9a9dc19c3acc50e0cd56ab267487aa) initially used bounded-size fibers. [Euler's independent extension](https://github.com/eliottcassidy2000/math/commit/b00474e78f44f3a2ce6dcde993f469fb58ce2738) packs Θ(sqrt(k)) blocks if one asks for each prime to exceed the entire variable diameter. Counting bad prime divisors instead of bounding that diameter gives **exp(Θ(k)) words**.

Fix a base b divisible by six, any number d of retained positional moments, and a prime log-scale α>0. Take 0<θ<min(1,α) and a balanced k-digit word. Center a band of W≈θk digits at the greedy zero/one cut, W a multiple of ℓ=2^(d+1). On each independent ℓ-digit block choose either Thue–Morse parity class, filling all higher positions and none below the band. The 2^(W/ℓ) assignments match in all the first d moments, with common first-moment deficit E=W²/8. This follows because each parity class contributes half the positional sum of its block, while the maximal choice fills the upper half of the entire band.

Every word in the **full** resulting fiber represents a partition of its displacement E from the maximum. For t>0, Euler's generating function gives
```
log p(E) ≤ tE + log prod_(j≥1)(1−e^(−tj))^−1
         ≤ tE + (1/t) sum_(r≥1) 1/r² < tE + 2/t.
```
Choose t=sqrt(2/E), yielding at most exp(W) words, independently of where the extra moments cut. Choose any two different words A,B in that fiber. For each U there are O_b,α(1) prime divisors of each nonzero difference A−U or B−U in [exp(αk),2 exp(αk)], because the difference has magnitude <b^k. Thus at most O(exp(θk)) primes in this band fail to separate A or B from another word. By the prime number theorem, almost all primes in the band are available. Choose two distinct ones and use the short [common suffix construction](https://github.com/eliottcassidy2000/math/commit/d3eb072e4e9a9dc19c3acc50e0cd56ab267487aa): one prime mark pins A, the other B, each to first power, with no joint hit. It suffices to take a suffix of length log_b(pq)+O_b(1). If θ<α/2 then counting differences between all pairs gives almost-everywhere full injectivity as well. These are exponential fibers but still exponentially sparse relative to the entire balanced histogram. They do not obstruct an averaged prime main term.

## A distinction visible after switching actual divisors

In the two second-moment twin witnesses of the [companion note](https://github.com/eliottcassidy2000/math/commit/d3eb072e4e9a9dc19c3acc50e0cd56ab267487aa), both n+1 are divisible by **750**, and both n+3 by **4**. After switching to these common cofactors, the first start has prime quotients (15739,2951063); the second has (81007,15188813), with **81007=59·1373**. Thus the common count, two positional moments, two cofactor gates and original twin primality still do not determine the switched quotient status. This is a finite obstruction, not a substitute for the pooled estimate.
