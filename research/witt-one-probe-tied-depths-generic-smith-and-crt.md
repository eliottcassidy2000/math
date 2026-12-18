# Tied probe depths can attain the same full Smith staircase

[The distinct-depth staircase](https://github.com/eliottcassidy2000/math/blob/988c1da0b782182de758c272a54abbb748a7e63b/research/witt-one-probe-per-site-all-smith-depths.md) has no cancellation for arbitrary units. With ties the units matter, but **every depth pattern** still attains the same staircase after choosing one common algebraic rule for the residue normal digits and suitable named sites.

Let A=a+b, J=min(a,b), N=(a+1)(b+1), and write j₁≤…≤j_N for the multiplicity list with A−2j+1 copies of j. Prescribe arbitrary positive depths k₁≤…≤k_N, with ties allowed. Write M=A+1 and E=A+(A−1)J. Over a DVR with residue field of size >N(E+1)+1, one can choose distinct nonzero ξ_i and lift sites x_i to arrange y_i−x_i=π^k_i·(ξ_i^M mod π). Then the r-th determinantal exponent is exactly
```
Δ_r = Σ_(i=1)^r k_i j_(r+1−i)
```
for every r. The same integer points can implement arbitrary tied or untied depth orders on a finite bank of sufficiently large rational primes.

## Why tied leading terms can be kept apart

Use the integral diagonal-power basis of the cited proof, with column (j,d) where 0≤d≤A−2j. Its leading coefficient in row i is ξ_i^(Mj+d), with valuation j k_i. The exponents Mj+d are pairwise distinct, all at most E. The usual rearrangement bound on any minor is Δ_r. Select the r least-depth rows and r columns with lowest j, breaking a partial column group by increasing d. The coefficient of π^Δ_r in this minor, reduced modulo π, is a polynomial in the named ξ_i: it is the signed sum over exactly the minimizing permutations, each contributing its exponent in each row. Distinct permutations give distinct monomials because the column exponents are distinct. The polynomial is nonzero in every characteristic, including characteristic two. This retains the tied terms rather than applying a false factorization into depth blocks.

Multiply these N nonzero polynomials by ∏ ξ_i and ∏_(i<i') (ξ_i−ξ_i'). The resulting polynomial has degree at most NE+N in each variable. A nonzero polynomial of each variable degree <|k| cannot vanish on all of k^N (induction by univariate interpolation), so all the leading coefficients and all marked distinctions can be achieved simultaneously. The displayed size bound is sufficient, not claimed necessary. Choose x_i by CRT on the residue fields of the rational primes, then choose y_i−x_i by CRT modulo p^(k_(p,i)+1) at each prime with unit digit ξ_(p,i)^M; this prescribes the normal layer in the same integer frame, despite different depth orders. It is still a free-probe construction, not a proof that the original Witt comparison supplies such marks.

Small example: a=b=2, choose ξ_i=i for i=1,...,9 in F_13 and let all nine depths equal k. The first eight selected column exponents are 0 through 7, so their leading minors are Vandermondes. For the ninth add exponent 10. Its Vandermonde quotient is h₂(1,...,9)=((Σ i)²+Σ i²)/2≡11 mod 13, a unit. Thus the exact losses here are five zeros, three k's and one 2k even though all depths tie.
