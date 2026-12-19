# An unconditional exceptional-set estimate for Erdős #367 and #935

For fixed block length k, define P(n)=∏_{i=0}^{k−1}(n+i), A(n)=Q_2(P(n)), B(n)=∏_{i=0}^{k−1}Q_2(n+i), with Q_2 the powerful part. These are the observables in [#935](https://raw.githubusercontent.com/google-deepmind/formal-conjectures/main/FormalConjectures/ErdosProblems/935.lean) and [#367](https://raw.githubusercontent.com/google-deepmind/formal-conjectures/main/FormalConjectures/ErdosProblems/367.lean). For every fixed eta>0,
```
 #{X≤n≤2X : A(n)≥X^(2/3)}  ≪_(k,eta) X^(2/3+eta).
```
The same holds for B(n) (in fact B≤A). In particular the exponent-2 bound holds outside an exceptional set of this size, without an abc input. This does not control all n or exclude infinitely many sparse outliers.

## Eliminate the shared small-prime seam

For each prime p, assign its contribution to one term n+i with the largest p-adic valuation. Put its full prime power into q_i if that largest valuation is at least 2, otherwise omit p. The resulting q_i are powerful, pairwise coprime, and each divides n+i. For p≥k at most one term is divisible, so there is no loss. For p<k each other positive valuation is ≤floor(log_p(k−1)) since the difference of the two indices is a nonzero integer of absolute value ≤k−1. Even when all valuations are one the total loss is bounded by a k-dependent constant. Thus ∏ q_i≥A(n)/C_k. This also proves A(n)≍_k B(n) pointwise; the upper-bound parts of the two problems really are equivalent, not just analogous.

## Two ways to charge a large powerful part

Put Y=X^(2/3)/C_k. If some q_i≥Y, sum over all powerful possible values q≤2X+k. The elementary count of powerful q≤U is O(sqrt U): write q=a²b³ with b squarefree and sum sqrt(U/b³). The count of starts in this first case is
```
 O_k( X sum_{q≥Y, powerful} 1/q + sqrt X )
 = O_k(X/sqrt Y + sqrt X).
```
Here q|n+i gives at most X/q+1 starts and the reciprocal tail is bounded by dyadic summation.

Otherwise take a shortest prefix of the q_i whose product reaches Y; it exists and its product Q lies in [Y,Y²). Because the factors are pairwise coprime, Q is powerful and each prime power in Q is assigned entirely to one offset. For each Q the possible residue classes of n modulo Q are at most k^ω(Q) by the Chinese remainder theorem. This is O_(k,eta)(Q^eta) (each prime large enough absorbs k into its eta power; finitely many small primes contribute a constant). Hence the second case is bounded by
```
 O_(k,eta)( sum_{Y≤Q<Y², powerful} Q^eta (X/Q+1) )
 = O_(k,eta)( X Y^(-1/2+eta) + Y^(1+2eta) ).
```
Optimizing the two costs X/√Y and Y is the reason the power 2/3 appears. Relabel eta to obtain the claimed bound. For k=1 the first case suffices directly.

## What the linked work closes

The [Foundation‑0 study](https://raw.githubusercontent.com/Foundation-0/math0/feat/abc-erdos-closures-and-sharpened-bound/studies/abc-erdos-closures/README.md) reports compositions through the imported abc theorem; its upper-bound reduction is not independent of that theorem. The #935 formal statement records the Pell construction for the opposite, unbounded-ratio lower result. Those are different quantifiers: the latter is compatible even with our sparse-exception estimate. The count above uses no effective abc constants and does not independently verify the imported formalization. The two selection costs also make clear why this argument is not yet an all-start proof: the CRT remainder permits sparse starts with especially aligned large powerful components.
