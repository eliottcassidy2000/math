# Exact rank-two Frobenius erasure banks, for a chosen witness and in the worst case

Extend the [trace-dual erasure theorem](https://github.com/eliottcassidy2000/absolute-shtuka/commit/2e8f270e359b00b6418aec5503da38adbe1775ff) for the Project 11 one-witness descent. Let K=F_(p^e), e>=2, and take a coefficient space with F_p-basis alpha,beta. Put d=[F_p(beta/alpha):F_p], a divisor of e greater than one. Write S for a set of distinct exponent positions modulo e and let t be the erasure budget.

**Exact rule.** For this witness every t-erasure pattern leaves full descended rank iff
```
|S| - max_(0<=r<d) #{i in S : i=r mod d} >= t+1.
```
The minimum number of positions is ceil(d(t+1)/(d−1)), provided this is at most e; otherwise no bank works. Consecutive positions attain the bound. Uniformly over all rank-two witnesses, replace d by the smallest prime divisor q of e in the minimum. For the uniform criterion on an arbitrary S, test each prime divisor of e in the displayed inequality.

**Proof.** In the two coefficient coordinates, normalize row i by alpha^(p^i). The result is (1,(beta/alpha)^(p^i)), so two rows are dependent exactly when i,j occupy the same phase modulo d. The largest rank-at-most-one subset of S is therefore its largest phase, including the possibility that all rows lie in that phase. To destroy the rank requires at least |S| minus its size in deletions. This proves the criterion. Pigeonhole gives phase load at least ceil(|S|/d); consecutive positions achieve exactly this maximum load, so solve floor((d−1)|S|/d)>=t+1. For uniformity, a phase modulo any composite d lies inside a phase modulo each of its prime factors. Conversely every prime divisor q occurs as the ratio degree of a witness by taking any element of F_(p^q) outside F_p. This proves the worst case without assuming random offsets.

For degree 6 the minimum is 4 for one erasure and 6 for two, but a named witness with ratio degree 3 or 6 needs just 3 for one erasure. Exhaustive checks over 35,956 nonempty (bank,degree) cases up to e=13 confirm the named-witness formula. Duplicating exponents modulo e is not allowed; allowing repeated reads is a different cost model.

**Bridge.** The [MC3 frieze return](https://github.com/eliottcassidy2000/math/commit/387f26ec5ef21df29e610d03580a71db71b8a032) counts gcd(a,N) for a fixed stride; here one needs the largest surviving load in each indexed return phase, not just the number of phases. The [odd-board cubic transposition analysis](https://github.com/eliottcassidy2000/math/commit/93ff39db4e36d96013bf64e31d39d55dcb452f8d) gives another degree-two phase source. Applied there, the rank-two rule needs the actual coefficient ratio in the quadratic subfield but outside the prime field: merely listing eligible addresses does not prove that assumption. This is read recovery of a chosen local witness, not a common integral pivot or an upstream source-membership theorem.
