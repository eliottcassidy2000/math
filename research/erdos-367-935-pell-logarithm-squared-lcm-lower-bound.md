# A nearly squared-logarithm lower bound for Erdős #367 and #935

For each fixed eta>0 there are arbitrarily large n with
```
B_2(n) B_2(n+1) B_2(n+2) >= n^2 (log n)^(2−eta).
```
Consequently the same lower bound holds for the powerful part of the whole block. This is unconditional, and extends the lower-bound direction only. The upper exponent 2+o(1) remains open in this note.

## Compress the simultaneous Pell clocks

Use the van Doorn–Tao Pell family: alpha=3+sqrt(8)=(1+sqrt(2))^2, alpha^j=x_j+y_j sqrt(8), n_j=8y_j², n_j+1=x_j². Both n_j and n_j+1 are powerful. [Hughes's finite-prime Pell construction](https://github.com/scottdhughes/erdos367) uses p≡5 mod 8 to force p² into n_j+2. In place of multiplying all the periods, take their lcm.

Let P_X={p≤X : p prime, p≡5 mod 8}, h_p=(p+1)/2, R=∏p, H=lcm(h_p), and L=lcm(p h_p), where the products and lcms range over P_X. These numbers are odd, with R|L and L|RH. At such a p, Frobenius sends sqrt(2) to −sqrt(2). Since (1+sqrt(2))(1−sqrt(2))=−1, we have alpha^(h_p)≡−1 mod p and hence alpha^(p h_p)≡−1 mod p², by expansion at −1. Thus alpha^L≡−1 mod p², because L/(p h_p) is odd. Take j=(L−1)/2. Directly,
```
4(x_j²+1) = alpha^(−2j) (alpha^(2j)+alpha)(alpha^(2j)+alpha^(−1)).
```
The second factor in parentheses vanishes modulo p². So R² divides n_j+2 and, being powerful, is no larger than B_2(n_j+2).

## The phase overhead is subexponential in X

Claim: log H=o(X). Prime-power levels q^a with a≥2 contribute at most O(sqrt(X) log X): there are at most sqrt(X) eligible primes q and each contributes at most log X. Fix a small delta>0. Primes q≤delta X contribute O(delta X) by the Chebyshev bound. If q>delta X divides some h_p, then p=2a q−1 with a a positive integer bounded in terms of delta alone. For each fixed a, the two distinct linear forms q and 2a q−1 are simultaneously prime for O_a(X/log²X) integers q≤X by the [two-linear-form upper-bound sieve](https://ford126.web.illinois.edu/sieve2023.pdf#page=19). This costs only O_delta(X/log X) in log H. First take X to infinity and then delta to zero. No lower-bound prime-pair conjecture is used.

The prime number theorem in the class 5 mod 8 gives log R=(1/4+o(1))X, so log L=(1/4+o(1))X as well. Since n_j=(alpha^(2j)+alpha^(−2j)−2)/4, one has log log n_j=log L+O(1). It follows that R²=(log n_j)^(2+o(1)); multiply by n_j(n_j+1). No all-starts estimate is claimed.

## Where this improves the construction

Using a product of the named periods spends the h_p part separately for every prime. An lcm pays once for each prime-power mark. The archived [divisor-period bank](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/divisor-bank-null-address-core.md) gives this shared-cost lens; it is the sieve bound on the lcm that turns it into the asymptotic improvement. Compare the [exact named Pell residue criterion](https://github.com/eliottcassidy2000/math/blob/20a3dba7d4c884edbde2954b7d04b7c4bea24292/research/gauss-erdos-367-935-sharp-transfer-and-marked-pell.md), which gives admissible phases but not their asymptotic shared cost.

**Limit of this certificate.** For single-branch marks certified by p^(a_p−1) h_p | L with a_p≥2, the charged prime powers satisfy ∏p^(a_p−1)|L. Hence the guaranteed factor ∏p^a_p is at most L². The exponent 2 is optimal *for that charging rule*, not an upper bound for the actual powerful part (extra lift depth or other branches need not obey the rule).

**Replay.** For cutoffs 13, 50, 200, 1000 and 10000, there are respectively 2, 4, 13, 43 and 314 admitted primes. The L values have 4, 8, 34, 153 and 1466 decimal digits. In each case modular powering of (3+sqrt(8))^((L−1)/2) modulo every admitted p² verified x_j²+1 ≡ 0. The first small board has L=1365, j=682, and 5²·13² divides n_j+2.

The owner-linked [Lean files](https://github.com/Foundation-0/math0/tree/feat/abc-erdos-closures-and-sharpened-bound/studies/abc-erdos-closures/lean) take FCAbc as an argument in the relevant _of_abc upper lemmas. The argument above does not import them or claim verification of the upstream abc theorem.
