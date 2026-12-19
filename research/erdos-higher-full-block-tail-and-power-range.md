# Sharp local tails for every higher-full threshold

Fix r≥2 and k≥1. For a positive integer m, B_r(m) retains the full prime powers whose valuations are at least r. Put P=∏_(0≤i<k) B_r(n+i), Q=B_r(∏_(0≤i<k)(n+i)). Extend the [powerful-block local law](https://github.com/eliottcassidy2000/math/blob/e8d8b9e37c578179e301e42943b838460061c0b9/research/erdos-367-935-local-powerful-block-tail-law.md) and [Euler's two-thirds empirical range](https://github.com/eliottcassidy2000/math/blob/564956eab70e41b75ebf63fb14ee3f7798738ace/research/erdos-powerful-block-local-law-two-thirds-range.md) to the variants in the [formal statement of Erdős #367](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/367.lean).

For either T=P,Q, its stationary local law satisfies
```
Pr(T>Y) ~ C_(r,k,T) Y^(-(r−1)/r)(log Y)^(k−1),
C_(r,k,T) = [1/((r−1) r^(k−1)(k−1)!)]
             · ∏_p (1−1/p)^k E[p^((1−1/r)L_(p,T))].
```
The local exponents are the obvious marked reads from one Haar-uniform p-adic start: sum the site valuations ≥r for P, or retain their full sum if that sum is ≥r for Q. The two constants differ only at primes p<k. The empirical joint law on [X,2X] differs from the stationary pair by O_(r,k,ε)(X^(-(r−1)/(r+1)+ε)) in total variation. In particular the same sharp asymptotic holds unconditionally whenever Y→∞ and Y≤X^(r/(r+1)−δ), for fixed δ>0. The pointwise higher-full conjectures are outside this range.

## Stationary tail

For p≥k the local moment at s is 1−k/p^r+k(1−1/p)Σ_(a≥r)p^(a(s−1)), since at most one slot can be divisible by p. Remove ζ(r−rs)^k. Its cancellation of the first degree-r term leaves absolute convergence of the signed coefficient series H(s)=Σ_d c_d d^s throughout the real coefficient-norm range s<r/(r+1). The leading residual is O_k(p^(r(s−1)−1)); the next term is O_k(p^((r+1)(s−1))); the squared leading terms are also summable in this range. The finite small-prime factors remain summable for s<1 since only one slot can have arbitrarily high valuation there. Thus the stationary weights are the convolution over d a^r with coefficients c_d τ_k(a)/a^r. Partial summation of the elementary divisor summatory asymptotic gives
```
Σ_(a>Z) τ_k(a)/a^r ~ Z^(1−r) (log Z)^(k−1)/((r−1)(k−1)!).
```
Insert Z=(Y/d)^(1/r), dominating by the absolute coefficient norm at 1−1/r plus a positive slack. The constant above follows and is positive by the Euler product. The local almost-sure product is finite because the large-prime success probabilities are k/p^r.

## Empirical error: the reciprocal tail and endpoint rounding balance

An r-full integer has a representation a^r∏_(j=1)^(r−1) b_j^(r+j) with b_j squarefree: separate each exponent by its residue modulo r. Summing over b_j shows that the number up to T is O_r(T^(1/r)), since each exponent (r+j)/r is strictly larger than one. Its reciprocal tail above Z is O_r(Z^(-(r−1)/r)).

The [marked higher-full seam](https://github.com/eliottcassidy2000/math/blob/829e7d774380747f7af1c80b303e4525303d05bd/research/erdos-367-higher-full-strong-constant-factorial-regime.md) is periodic modulo ∏_(p<k)p^r, and bounded for fixed k,r. Alternatively this follows directly because the discrepancy exponent sums exactly those valuations <r whenever the combined valuation is ≥r; both data are determined by the same capped digits. Fix this residue and invert bounded tests on the r-full divisor poset: the exponent chain is 0,r,r+1,…, and each nonzero level has one predecessor in the Möbius inversion. For a tuple with product D the coefficient and the number of tuples per D are O_(k,ε)(D^ε). An admissible tuple has CRT modulus at least D/C_k since all shared gcds divide fixed offset differences. Thus truncating the p-adic inversion at Z costs O(Z^(-(r−1)/r+ε)); the empirical main term has individual CRT endpoint error O(1/X), totaling O(Z^(1/r+ε)/X).

To bound actual starts with P>Z, first charge a single B_r>Z by the reciprocal tail. Otherwise stop multiplying the marked B_r factors when the product first exceeds Z. Its product b lies in (Z,Z²], and its congruence gives at most O(X/b+1) starts. Keep both terms even if b>X. Summing over r-full b and its marked factorizations costs O(X Z^(-(r−1)/r+ε)+Z^(2/r+ε)). At any actual start the whole inversion weight is O(X^ε), by the divisor bound on its k actual terms. Therefore the discarded empirical tail is controlled by the same estimate after normalization, with harmless epsilon loss. Set Z=X^(r/(r+1)) and balance the reciprocal and rounding contributions. Comparing this error to the stationary tail proves the growing-threshold range.

The [Ferrers depth chain](https://github.com/eliottcassidy2000/math/commit/e89af5ec9fe113a652735599f5f2b884fe56a005) removes the nonexistent exponent levels before inversion; the [Collatz first-hit ledger](https://github.com/eliottcassidy2000/math/blob/03e37b81aba9a4fe70af5ce2fb12328fa9e95e42/research/collatz-first-hit-endpoint-budget-local-law.md) isolates the one product crossing; and the [dyadic branch moment law](https://github.com/eliottcassidy2000/math/blob/7c6cc34a8de8dde291e260d0450f10659f11f1b0/research/markoff-dyadic-uniform-target-full-distribution-and-moments.md) separates a changed entry weight from the tail exponent. Here changing r moves both the tail exponent and the optimum rounding threshold.

## A growing named residue bank

Carrying n mod M in the test changes only the truncated CRT rounding term, from Z^(1/r+ε)/X to O(M Z^(1/r+ε)/X); it does not multiply the actual first-crossing tail. Retain the same residue when undoing the seam. Choose Z=min(X^(r/(r+1)),X/M) for 1≤M≤X. The total variation joint error is therefore
```
O_(r,k,ε)(X^ε [X^(-(r−1)/(r+1)) + (M/X)^((r−1)/r)]).
```
This extends the [r=2 growing-bank estimate](https://github.com/eliottcassidy2000/math/blob/836991d4c5e21e1fd74636841a68ac0841beb786/research/erdos-powerful-block-growing-marked-residue-law.md): at general r, banks up to X^(1/(r+1)) preserve the unmarked accuracy at exponent level. This approximates the shared-address law with the marked bank, not an independently sampled bank.
