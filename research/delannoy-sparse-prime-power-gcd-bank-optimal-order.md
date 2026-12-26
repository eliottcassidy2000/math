# Sparse Delannoy coefficient bank: exact bounded divisor read and sharp asymptotic size

**PROVED.** For fixed positive integer weight a, read Q_a(x)=(1+(a−1)x)/(1−x), g_k(n)=[x^k]Q_a(x)^n/a. The [prefix gcd theorem](https://github.com/eliottcassidy2000/each-problem/commit/62fc4ff30ba48b81211b9990c240fbe7f269c94b) gives the full gcd through K, with exactly primes dividing a invisible. Here we classify the leading-order minimum number of coefficient indices needed when the bank must work for every n. Include n=g_1 as a gcd anchor (it is given as input anyway). No faster factoring or primality algorithm is claimed.

Let S_K(a)={p≤K : p prime, p∤a}. Then a bank consisting solely of prime powers
```
B_K(a)={1} ∪ {p^f≤K : p∈S_K(a), f≥1}
```
gives exactly the same gcd as the entire length-K prefix, for every n≥1. Proof: put e=v_p(n). For p∤a the prefix valuation is max(e−floor(log_pK),0). If e>0 choose f=min(e,floor(log_pK)), which is ≥1 when p∈S_K(a). The single-coefficient formula in the cited theorem gives v_p(g_(p^f)(n))=e−f. The full gcd divides every coefficient, and this selected coefficient attains the needed valuation. For invisible primes and primes >K the anchor is sufficient. This works independently at every prime and proves equality. No intermediate rows of the unimodular transform are needed.

## Universal lower bound: maximal powers cannot share a read

For each visible prime p≤K let q_p=p^floor(log_pK), its maximal power within the bank. Suppose a universal choice of indices A⊆[1,K] plus the anchor works for all n. Test n=q_p. In F_p[[x]] freshman's dream gives Q_a(x)^(q_p)=Q_a(x^(q_p)), since q_p is a p-power. As a is a unit mod p and Q_a has coefficient a at every positive degree,
```
g_k(q_p) ≡ 1 mod p when q_p|k, and 0 otherwise.
```
The true bounded gcd is coprime to p, so the chosen bank has to include at least one positive multiple of q_p. For any p≤K, q_p>√K: otherwise p≤q_p≤√K and p q_p≤K contradicts maximality. Two distinct maximal prime powers are coprime and their product exceeds K; no coefficient index can serve both. Therefore at least |S_K(a)| distinct nonanchor reads are necessary.

The sufficient bank has ∑_{p∈S_K(a)} floor(log_pK) nonanchor reads, which differs from |S_K(a)| by at most √K log₂K (only p≤√K can contribute extra powers). In particular for fixed a,
```
|S_K(a)| ≤ minimum universal nonanchor reads ≤ |S_K(a)|+O(√K log K),
i.e. minimum ∼ π(K).
```
The last asymptotic uses the classical prime number theorem (or just its usual elementary order bounds to show the displayed error is o(π(K))). The same lower bound counts coefficient evaluations across a menu of weights as long as every visible prime is to be read: at a weight divisible by the tested prime its missing valuation cannot be repaired by that read. Two coprime weights repair the alphabet; one need only read each prime power at a weight not divisible by its prime. Thus complementary banks do not require duplicate reads of visible prime powers.

## Smaller depths: sharp necessary constraints specific to the weight

For ordinary binomial weight a=1 and any p^f≤K, set n=p^f. Then g_k(n)=binom(n,k), which is 0 for k>n and divisible by p for 0<k<n. The bank must contain k=p^f itself. Hence every prime-power index is mandatory and the bank above is exactly minimum (with the anchor supplied).

For Cayley weight a=2 and an odd prime p, use n=2p^f. Frobenius reduces g_k(n) mod p to zero unless p^f|k, and at k=p^f j it reduces to g_j^(2)(2)=2j. Therefore a universal Cayley bank must contain an index of **exact** valuation v_p(k)=f at each visible prime-power depth f≤floor(log_pK). This is stronger than requiring merely a multiple of the maximal power. Such demands may share an index at distinct primes only if the product of their powers is ≤K. In particular all prime powers above √K require distinct reads (same prime at different depths cannot share a read either). It is not proved that every bank satisfying this divisibility constraint suffices, because other n can have additional coefficient cancellations. The safe bank reads p^f itself. A one-read-per-prime strategy based solely on the largest power does not universally repair the small escaped depths, as n=2p^f demonstrates whenever a larger read exists.

## Meaning of the sparse register

The prime-power selection distinguishes a bounded factor bank from an arbitrary prefix, while the lower bound charges the need for *named independent prime axes*. It is a statement about the gcd observer, not about general computations using the integer n. See [divisor-bank null-address core](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/divisor-bank-null-address-core.md) for a different arithmetic resource problem where independent prime coordinates and their overlap must also be kept. The formal [Cayley p-adic group](https://github.com/eliottcassidy2000/math/blob/9b4e1d914b0c90a34822b44105ba7215e0e34c90/04-computation/padic_cayley_s116n.py) supplies the multiplication law; the fresh finite-index read selects literal prime powers, not a real eigenvalue distinction between primes and composites.
