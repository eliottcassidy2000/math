# One primewise congruence tree prices all named return lags

2026-12-16. Extends [the nested ternary commutator test](https://github.com/eliottcassidy2000/math/blob/70dcc97a38e15d8bdff23684b0eae7408b4057c8/research/collatz-nested-return-lags-ternary-commutator.md) from p=3 to every odd prime, including slopes that are one modulo the prime. It also handles **exact** valuations rather than just lower bounds. A finite named shortcut word fixes one dyadic seed class. These tests price finite residue constraints on that class; they do not guarantee a return in real height.

## Normalize each return once

For a chosen prefix i write its magnitude map as (3^o_i x+B_i)/2^k_i, with the rail sign absorbed into B_i. Set A_i=2^k_i-3^o_i. Each positive-duration A_i is nonzero. The p-adic valuation of the return displacement, for an odd prime p, is v_p(A_i x-B_i), unchanged if table labels 4x+sigma are used instead. To ask for depth at least e_i, apply the following:
- Put u_i=v_p(A_i). The condition is impossible if v_p(B_i)<min(e_i,u_i).
- If e_i<=u_i and that check passes, there is no restriction on x.
- Otherwise r_i=e_i-u_i>0 and the condition is one congruence x=c_i mod p^r_i, where c_i=(B_i/p^u_i)/(A_i/p^u_i) in Z_p.

All active congruences are compatible exactly when every pair of centers agrees to the smaller precision. Equivalently, for each active i,j,
```
v_p(A_j B_i - A_i B_j) >= u_i+u_j+min(r_i,r_j).
```
When compatible they cost only the largest R=max r_i extra p-adic seed digits, and the surviving seeds have relative density p^(-R) inside the named dyadic cylinder. Odd primes combine by ordinary CRT; there are no additional finite parity constraints. At nested lags U and UW, write the affine maps with rational coefficients whose denominators are powers of two. The normalized cross determinant is exactly the constant term of the difference between the two compositions UW and WU, up to an overall sign. This follows by substituting F_W(F_U(x)); all slopes commute.

## Exact requested valuations

First apply all lower bounds. To ask for v_p(A_i x-B_i)=e_i exactly, exclude the solution of the same condition at e_i+1. If that stronger condition is impossible it excludes nothing. If it is universal it excludes everything. Otherwise it is a single congruence at precision r_i'<=R+1. On the surviving depth-R class it therefore excludes either nothing, all, or one of its p children at depth R+1. Distinct excluded children count only once. Relative density is exactly p^(-R)(1-c/p), where c is the number of distinct excluded children, unless the entire class is already forbidden. This is the full valuation tariff for any number of named lags at one odd prime.

Example: in the two-odd-hop packets (1,3) and (2,2) the slope numerator is 9 and denominator 16, so A=7 in both. The signed carries are 5sigma and 7sigma. At p=7 the first packet cannot return even to depth one; the second returns at depth one for **every** admissible seed. A return of depth e>=2 for the second costs only e-1 digits, x= sigma mod 7^(e-1). Comparing only the two equal slopes would miss both the veto and the saved digit.

## A separate no-go for one slope-one modulus across different durations

If a common modulus Q coprime to 6 is to make two named packet slopes both one, with clocks (k_1,o_1),(k_2,o_2), then for nonzero determinant Delta=k_1 o_2-k_2 o_1,
```
Q divides gcd(2^abs(Delta)-1, 3^abs(Delta)-1).
```
Eliminate the powers of 3 or 2 from the two unit congruences. In particular neighboring continued-fraction return clocks (abs(Delta)=1) cannot share any nontrivial slope-one modulus. Also two otherwise identical blocks with one extra length-one odd hop have slope ratio 3/2, and hence no common slope-one modulus at all. This obstructs that specific [endpoint aggregation mechanism](https://github.com/eliottcassidy2000/math/blob/60196101581b2ec02bb388914d1e614b5642eae2/research/collatz-growing-wheel-aggregates-hidden-gap-count-in-one-read.md); it does not rule out proportional block lengths or a designed weighted aggregate that does not require both slopes to be one.
