# Subpower sparsity of all balanced positive dyadic cubic hits, by a uniform Ridout bound

22 December 2026. This extends [the cube-gated sparse alias theorem](https://github.com/eliottcassidy2000/math/blob/eacbafb0cb4965e68e11b69867c53aaf633a4e2d/research/gauss-fermat-all-scale-cube-gated-subpower-positive-aliases.md) by removing the cube-gate progression altogether. It complements the explicit density-one theorem for independent signed dyadic coefficients of Erdős and Riemann. The new stronger count is *ineffective* and for the positive balanced coefficient chart only. No negative Vieta basin or unrestricted Fermat factor is excluded.

**Theorem.** Among all integer triples (a,b,s) with a=2^r, r≥1, 2≤b≤B, s≥1, the number for which
```
a²s³+a²s²+bs−1=2^k
```
for an integer k≥0 is O_ε(B^ε) for every ε>0. This counts all triples, not just coefficient values, uniformly over every positive dyadic scale a. More precisely for each 0<η<1,
```
a² ≤ C_η b,
2^((1−η) floor((k−2r)/3)) ≤ C_η (1+b/a²),
k ≤ (3/(1−η)) log₂ b + C'_η.
```
The constants are independent of a,b,s,k but ineffective in the usual Ridout sense. In particular the asymptotic upper limit of k/log₂ b is at most 3 as b grows along actual hits.

## Proof: the fixed 1/3 shift and a denominator containing only 2

We use the standard denominator-restricted consequence of [D. Ridout, Rational approximations to algebraic numbers, Mathematika 4 (1957), 125–131](https://doi.org/10.1112/S0025579300001182), or [his p-adic extension, Mathematika 5 (1958), 40–48](https://doi.org/10.1112/S0025579300001339): for every real algebraic irrational number α, η>0, and all reduced fractions p/q with q a power of 2, there is a positive (ineffective) constant C(α,η) such that

    |α−p/q| ≥ C(α,η) q^(-1−η).

Indeed the p-adic factor for the denominator is 1/q. Finiteness of exceptions allows the constant to be made positive for all such fractions. For rational α=3 the lower bound on an *unequal* rational with denominator q is instead 1/q.

Here 2^k>2a² since b≥2,s≥1, so k≥2r+2. Put
```
k−2r=3j+c, 0≤c≤2,
Y=2^j 2^(c/3), Z=s+1/3.
```
By the actual cubic identity, Y³=s³+s²+(b/a²)s−1/a², so Y≥s≥1. Completion of the cube yields exactly
```
Y³−Z³ = (b/a²−1/3)s −1/a²−1/27.
```
Consequently using Y²+YZ+Z²≥Y² and s≤Y,
```
|Y−Z| ≤ (2+b/a²)/Y.
```
Multiply by 3/2^j:
```
|3·2^(c/3) − (3s+1)/2^j| ≤ 3(2+b/a²) 2^(−2j).
```
The only possible algebraic targets are 3, 3·cube_root(2), 3·cube_root(4), independent of a and b. If c=0 the two rationals are unequal since 3·2^j≠3s+1. If c=1,2 use Ridout. Reducing the displayed rational merely lowers its denominator q below 2^j and retains a power of 2, so the lower bound in every case is at least c_η 2^(−(1+η)j). Comparing gives the claimed uniform bound on 2^((1−η)j).

Now the original equation modulo a² implies a² | bs−1 because k≥2r. Since bs−1>0, a²≤bs−1. If a²>b, the bound just obtained gives 2^j≤(2C_η)^(1/(1−η)), and then s≤Y≤2^(j+1) is absolutely bounded independently of b. Hence a²≤C''_η b. If a²≤b this bound is automatic.

When a²≤b, taking base-two logs of the first bound gives
```
k ≤ 2r + 3/(1−η)·log₂(1+b/a²) + O_η(1)
  ≤ 3/(1−η)·log₂ b − [6/(1−η)−2]r + O_η(1).
```
When a²>b, j is bounded and k≤log₂ b+O_η(1). This proves the uniform height ceiling, including the informative tradeoff between scale and exponent.

Finally fix η=1/2. There are only O(log² B) possible pairs (r,k), by the uniform bounds, and every actual s divides 2^k+1 by reducing the cubic modulo s. Each such integer is O(B^6) up to an absolute ineffective constant. By the standard divisor bound it has O_ε(B^(ε/2)) divisors, after choosing the divisor-bound exponent small enough. For each divisor s, b is uniquely recovered by
```
b=(2^k+1)/s−a²s(s+1).
```
Absorb the logarithmic pair count to get O_ε(B^ε) triples. QED.

## What this adds and what it does not

- The rational cube gate gave an effective subpower bound in particular congruence classes, using integer spacing. Ridout supplies the *same exponent bound for all coefficient classes*, even when the adjacent-cube gap is irrational.
- The earlier positive-basin density-one theorem for independent, signed powers of two has a larger scope and explicit saving; this sharper count tackles only the equal-coefficient positive chart and is ineffective. It cannot be used to compute a final rung without a separate effective method.
- The shift is essential: comparing Y directly to s gives only an O(2^-j) approximation in the rescaled chart, which Ridout cannot preclude. The forced +1/3 aligns the next coefficient exactly, leaving the O(b 2^-2j) error.
- This does not establish a bound on negative-basin hits or the unrestricted Fermat-prime question. It says that actual positive dyadic aliases across all balanced scales are extremely sparse, even without prime-neighbor or unit-group filtering.

Three historical routes: [September Collatz base-3/2 poset and Ridout-critical Apéry coordinate](https://github.com/eliottcassidy2000/math/commit/29edafbab74c8042d264f5abbab28eec28c43b05) separates the simultaneous valuation from the size of a numerator; [two-digit model and full finite-prime Ridout bounds](https://github.com/eliottcassidy2000/math/commit/2861f20a5e3e7d9a87977d04f8ff0aab4a34fd09) warns that a restricted denominator alone does not force digit richness; [table-free Roth three-mark dyadic moment decoder](https://github.com/eliottcassidy2000/math/commit/3e71256ac4e01b354919a6247a84675b4b271654) retains the actual offset before lifting. Here the marked +1/3 shift and fixed irrational targets make the denominator restriction useful rather than merely decorative.
