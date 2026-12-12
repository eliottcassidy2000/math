# An elementary first-shell heat inverse and a finite conductor search

This removes the primitive-divisor theorem and all finite exceptions beyond conductor 3 from the [first-shell inversion of Heraclitus](https://github.com/eliottcassidy2000/math/blob/230a9649d24fe98c75bd501ce3d247e58c77da8e/05-knowledge/results/heraclitus_tournament_heat_first_shell_lehmer_inverse_20261212.md). It also gives a finite candidate list from the exact shell amplitude, without bounding the unknown number of fixed marks in advance. The heat law and valuation-isolation step are as in that proof. The new input is an elementary norm argument for the particular quadratic unit here.

## A primitive prime from a norm inequality

Let K=Q(√3), α=−2−√3, A=|α|, and ρ=A⁻¹=2−√3. The conjugate of α is α⁻¹. For odd d>3, the absolute quadratic norm of Φ_d(α) is greater than A^φ(d)/e, where e is Euler's number. In fact the divisor-product formula for Φ_d gives
```
log |Norm Φ_d(α)| = φ(d) log A + 2 Σ_(m|d) μ(d/m) log |1−α^(−m)|.
```
The absolute value of the error is bounded above by 2 Σ_(m≥1) −log(1−ρ^m), strictly less than 2ρ/(1−ρ)^2=1. The strict inequality follows by summing −log(1−x)≤x/(1−x) and then using 1−ρ^m≥1−ρ.

At a prime ideal of residue characteristic p, write r for the order of the reduction of α. If Φ_d(α) vanishes modulo this prime, then d=r p^j with j≥0: in characteristic p, Φ_(r p^j) for p∤r and j>0 reduces to Φ_r raised to the power p^j−p^(j−1); the prime-to-p roots are simple. If j=0 and p≥5, this is the desired primitive order d. Otherwise:
* At 2 the reduction of α has order 1, so no odd d>1 occurs.
* At 3 there is one ramified prime, with residue degree one, and α reduces to 1. Only d=3^j is possible. Normalize v(√3)=1. Then v(α−1)=1 and Φ_3(α)=−3α has valuation 2, so v(α³−1)=3. Subsequent cubing increases the valuation by 2 each time by the binomial expansion: when v(y−1)≥3 the term 3(y−1) uniquely has minimal valuation in y³−1. Thus the norm contribution is 3².
* At unramified p≥5 with j≥1, an odd r divides p−1 or p+1. This uses either the split residue field F_p or, in the inert case, the norm-one relation α^p=α⁻¹. Since r is odd, every prime dividing r is smaller than p, so p must be the largest prime factor of d. The binomial expansion applied to α^r, a unit congruent to one, gives v((α^r)^(p^j)−1)=v(α^r−1)+j in the normalization v(p)=1. For d=r p^j, the cyclotomic divisor formula (the only contributing base divisors are multiples of r) therefore gives v(Φ_d(α))=1. Summing residue degrees over p contributes at most p² to the absolute norm.

If there is no primitive prime of characteristic ≥5, the norm is thus at most P², where P is the largest prime dividing d. For P≥5, φ(d)≥P−1 and A^(P−1)/e>P² (check P=5, then the exponential step exceeds the successive square ratio). For P=3, d≥9 gives φ(d)≥6 and the same strict inequality. This contradicts the norm lower bound. Hence every odd d≥5 admits a prime of characteristic ≥5 where α reduces with exact order d. Conductor 3 has one signed phase and gives the rational shell factor 1/2.

## A finite exact-algebraic inverse

The [translated heat law](https://github.com/eliottcassidy2000/math/blob/66822edf4b5a9f259ebd70d1fadb794969f79047/05-knowledge/results/ramanujan_sparse_tournament_heat_mark_inverse_20261212.md) yields a surviving lattice G Z². In the unshifted profile, the first nonzero positive-radius term gives G² and four times the amplitude
```
B = ∏_((d,u)) [(2+cos(2πu/d))/3]^(c_(d,u)),
```
where d>1 is odd, u is a unit modulo signs, and the finitely supported weights c are nonnegative integers. Factor the numerator of the absolute rational norm of B from Q(B) to Q. Each actual d≥5 has a primitive prime p≥5 from the preceding lemma. At some prime over p its factor has positive valuation, and every other factor has nonnegative valuation there because the displayed normalization has denominators only at 2 and 3. For the same reason at all primes over p, the prime cannot cancel from the rational norm. Thus the candidates for d≥5 are among odd divisors of p−1 or p+1 from this **finite** numerator prime list. Include conductor 3 separately.

For clarity, the isolating valuation is taken in K adjoined with the roots of unity of the common candidate lcm. This cyclotomic field of odd conductor does not contain K (2 ramifies in K), so the cyclotomic Galois action is full over K. For an inclusion-maximal candidate d, choose for each signed u a prime over a primitive prime such that ζ_d^u reduces to α. The factor is (ζ_d^u−α)(ζ_d^u−α⁻¹)/(6ζ_d^u), and in residue characteristic p≥5 only this signed phase at d contributes. Another contributing conductor would have prime-to-p part d, hence would be a multiple of d. No other remaining candidate can do that by maximality. Divide the valuation of the residual amplitude by that of the factor to get c_(d,u), remove all its factors, and descend. If only 3 remains, powers of 1/2 are unique. The candidate list may overcount; zero valuation removes a false candidate. This is a finite exact-algebraic procedure, not a running-time or noisy-numerical guarantee.

The normative obstruction is unchanged: after growing families, distinct unreduced inputs can have identical weights c and the same G. The result is about the marked square-port model, not a global descent theorem.

As a control, exact integer norm computations checked all 299 odd d from 5 to 601: with S_0=2, S_1=−4, S_(m+1)=−4S_m−S_(m−1), use product over m|d of (2−S_m)^μ(d/m), then remove the largest-prime power. Every residual norm exceeds one. The inequality, not this control, supplies the uniform proof.
