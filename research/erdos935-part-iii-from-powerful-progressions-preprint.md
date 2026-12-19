# Erdős #935(iii) follows from the December 14 powerful-progressions preprint

**Scope.** This is a checked deduction from the *announced* Theorem 1.2(ii) of [The Erdős–Mollin–Walsh conjecture and gaps in powerful progressions, OpenAI, December 14, 2026](https://mathcommunity.github.io/oai-math-revised/papers/The-Erdos-Mollin-Walsh-conjecture-and-gaps-in-powerful-progressions-December-14-2026/paper.pdf#page=1). This note does not independently audit the preprint's height theorem. It answers [the statement labeled erdos_935.parts.iii](https://github.com/google-deepmind/formal-conjectures/blob/323cdb6a8974a4a44973400c4a503126abad1156/FormalConjectures/ErdosProblems/935.lean), not part (i) or the exponent-two upper bound.

Let P(m) be the product of primes occurring to exponent exactly one, so the powerful part is Q₂(m)=m/P(m). Set χ=5/3−√(5/2)>0. The preprint explicitly states its triple bound
```
P((N−1) N (N+1)) > N^χ / 2345,  N≥2.
```
This alone answers the limit question for triples. Here is the full-width deduction, with uniform bookkeeping as width grows.

For k>=3, let M(n,k)=∏_{i=0}^{k−1}(n+i) and m=floor(k/3). Divide the first 3m sites into disjoint consecutive triples T_j of center n+3j+1, j=0,...,m−1. If p>=k, it divides at most one site in the full block. Therefore any such p counted in any P(T_j) is counted in P(M(n,k)), with no duplicates. A smaller p can be charged at most ceil(k/p) times to the triple singleton products, since each charge consumes at least one distinct site divisible by p. Define
```
B_k=∏_{p<k} p^ceil(k/p).
```
Then
```
P(M(n,k)) >= (∏_j P(T_j))/B_k > (n^χ/2345)^m / B_k.
```
Thus for fixed k,
```
Q₂(M(n,k))/M(n,k) < B_k·2345^m·n^(−χm).
```
Since M(n,k)/n^k tends to one, this gives #935(iii) at every fixed length covered by the question, with a pointwise rate. The width-two restriction is essential: the preprint itself recalls infinitely many pairs of consecutive powerful integers.

One may retain B_k for a completely explicit growing-width statement. By the classical estimates Σ_{p<k} log(p)/p=log k+O(1) and Σ_{p<k} log(p)=O(k), log B_k <= k log k+O(k). In particular, for any ε in (0,χ/3) and widths k tending to infinity with k<=n^(χ/3−ε), the displayed ratio is <= exp(−(ε+o(1))k log n). This estimate is for the ratio normalized by the actual product.

## A second, weaker transfer that uses only the stated gap theorem

For a triple starting at n, let S be the product of primes that are simple in at least one of its three sites. Multiplying all three sites by S² gives three powerful integers, with gap S² and center S²(n+1). With β=1−3/√10, the preprint's Theorem 1.2(i) gives
```
S > 52^(−1/(2(1−β))) (n+1)^(β/(2(1−β))).
```
The only simple prime that can disappear upon merging the original triple is 2. Hence P(T)>=S/2. This alternative also proves the limit, but its exponent (√10−3)/6 is weaker than χ. It uses no extrapolation from the exclusion of step one, and no assumption that the dilated progression is primitive.

[Gauss's transfer to threshold 12](https://github.com/eliottcassidy2000/math/blob/0b7e0a89c67024612f267f847900d72050e36b20/research/gauss-erdos935-threshold12-spectral-discard-transfer.md) prompted reading the stronger explicit statement in the preprint. The [existing exact local conversion](https://github.com/eliottcassidy2000/abstract-structures/blob/8739ac2bec5d8bf483d56575e5a56920de5cdd6a/abstract-concepts/erdos-367-935-exact-local-powerful-block-conversion.md) explains the distinction between singleton factors of the whole block and singleton factors at individual sites.
