# The Type II miss law with marked coordinates and the exact exceptional tilt

The [short-intersection transfer](https://github.com/eliottcassidy2000/math/blob/769d8d9105a3dd34dae3ef058f566180cabfe675/research/erdos_straus_composite_type_ii_miss_transfer_large_window_20261214.md) averages the exceptional character over one large prime. Since the miss event is an actual product, it can be integrated over **every** unmarked conductor coordinate. This gives a stronger error estimate and a conditional formula even when some conductor primes are fixed.

Use the same fixed numerator, composite short-row bank, and cofactor phase b. In addition fix arbitrary reduced residues at a subset T of its bank primes, and write Q=B*product_(q in T) q. Test misses only in the remaining coordinates. Uniformly over these choices, the formula below holds with the relative remainder specified below, provided
```
log Q + C_m log³(2K) ≤ c_m sqrt(log X)
```
for sufficiently large C_m and sufficiently small c_m. This is still a statement for the specified short-row bank.

## Exact form of the conditional tilt

Let f,χ,γ be the possible exceptional conductor, primitive real character and near-one integral ratio in the cited transfer, and let M be the independent miss product over the unmarked coordinates. If f does not divide the full modulus of the cofactor register and bank, or if f divides Q, the conditional miss probability is M plus the relative remainder below. In the latter case the fixed-residue tilt cancels in the conditional normalization, even if the exceptional class is disfavored.

In the remaining case let U be the unmarked bank primes dividing f. On the CRT factors express χ as the product of local characters, and let ξ be the product of their values on the coordinates already fixed (including the relevant factor of B). Then the conditional law is
```
M · [1 − γ ξ product_(q in U) (−sum_(a in Hit_q) χ_q(a) / [(q−1)(1−a_q)])]
    + M · O_m(exp(−c' sqrt(log X)) + exp(−c'' log²(2K))).
```
Here Hit_q is the actual hit subset of reduced residues for the given cofactor phase; a_q=|Hit_q|/(q−1). The local factor is simply the average of χ_q over its miss subset, rewritten using zero total mean. Thus the relative exceptional correction is at most
```
product_(q in U) a_q/(1−a_q) ≪_(m,ε) (product_(q in U)q)^(-1+ε)
```
for any fixed ε>0. The last bound uses the bank's a_q≪q^(-1+ε/2) and absorbs multiplicative constants per prime by enlarging the fixed constant for the finitely many small primes.

## Transfer with the extra pins

Run the same consecutive even/odd Bonferroni truncations of order O_m(log²(2K)) on only the unmarked primes. Each intersection is now a union of reduced CRT classes with initial modulus Q. Its total number of classes across all terms is still exp(O_m(log³(2K))), since each extra pin names **one** residue rather than requiring a sum over all residues modulo Q. The moduli satisfy the displayed range. Under the fixed pins the main-term measure is either uniform (f not supported, or f fully fixed after normalizing), or has density 1−γχ of mean one and is bounded by two. Hence its independent-model truncation error remains o(M). With the same choice of truncation order as in the transfer it is exp(−c log² K) relative to M rather than necessarily exp(−c' sqrt(log X)); one can get the exponential-in-sqrt error claimed in the formulas by using the exact correction and distinguishing the **prime equidistribution error** from the Bonferroni truncation remainder. More explicitly, the full relative remainder is
```
O_m(exp(−c' sqrt(log X)) + exp(−c'' log²(2K))),
```
. The first summand accounts for normalization as follows.

If f does not divide Q, the prime count for the fixed pins has ordinary main mass 1/φ(Q). If f divides Q and the pinned class is disfavored, its main mass is (1−γ)/φ(Q). The standard Siegel lower bound 1−β≳_ε f^(−ε) gives 1−γ≫min(1,(1−β)log X), so in the stated range it is not exponentially too small relative to the uniform error margin; take ε sufficiently small. The CRT class errors are therefore still exponentially small after dividing by the pin count and by M. In the fully fixed case it is important to apply Bonferroni to the already normalized uniform conditional main-term measure: doing so does not inflate its truncation error by 1/(1−γ). This proves the formulas with the explicit two-term remainder.

## Consequence without extra pins

In the original cofactor-phase setting, the unmarked conductor product differs from f by at most a fixed factor. If f is larger than a high enough power of log X, the displayed product bound beats any chosen inverse power of log X. If f is smaller, Siegel's lower bound makes γ exponentially small in a positive power of log X. Thus the **exceptional correction itself** is O_A((log X)^(-A)) for every fixed A, with ineffective constants, even though the short-truncation remainder separately depends on K. With many pins, by contrast, a nontrivial correction can survive if only small conductor coordinates remain free; the exact formula retains rather than discards it.

This extension does not enlarge the original exponent 1/6 for the uniform full-bank transfer, or settle the unrestricted Erdős–Straus problem.
