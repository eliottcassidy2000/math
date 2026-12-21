# Sharp primitive-lift fraction at each number of clock primes

[Euler's sharp clock-family bounds](https://github.com/eliottcassidy2000/math/blob/2ef568fe58772f6b0f2afc50bb2ad68faf68cffe/research/euler-riesel-sharp-primitive-lift-proportions.md) separate clocks with two primes from those with more. Fix **s≥3** distinct primes, and choose either the odd family or the even family. Write p₀<p₁<⋯<p_(s−1) for the s smallest allowed primes (3,5,… in the odd family; 2,3,… in the even family) and Q=∏_(i=1)^(s−1) p_i. The exact universal lower fraction in a compatible stride-fixed seam fiber is
```
1 − Q^(-2(p₀−1)).
```
It is attained at clock d=p₀Q with stride k=p₀, not at full stride. For three odd primes the minimum is 1−35^−4 at (d,k)=(105,3); for three even primes it is 1−15^−2 at (30,2).

## Bound all other strides

Let B=Q^(-2(p₀−1)). For ℓ|k, the shortening event B_ℓ means the lift already has period dividing k/ℓ. Euler's source-prime estimate applies in every compatible fixed fiber, with an unattainable lower fiber contributing zero:
```
Pr(B_ℓ) ≤ (∏_(p|d,p≠ℓ)p)^(-2(ℓ−1)).
```
For ℓ=p₀ this is at most B. For every larger prime use P=p₀p₁⋯p_(s−2) as a lower bound for the product of the other s−1 primes. The sum of all larger-prime bounds is at most P^(-2(p₁−1))/(1−P^−2), using all integers ℓ≥p₁. This is less than B/2: since p₁−1=2(p₀−1) in the two families, the ratio to B is (p_(s−1)/(p₀ P))^(2(p₀−1))/(1−P^−2). Bertrand's postulate and s≥3 give p_(s−1)<2 p_(s−2) and P≥p₀ p_(s−2), so the ratio is at most (2/p₀²)^(2(p₀−1))/(1−P^−2)<1/2.

If k contains p₀ and at least one other active prime r, choose a source prime p|d distinct from these two. Its prime-to-p cycle multiplicity drops by at least r(p₀−1) on deleting p₀, rather than merely p₀−1. Accordingly Pr(B_(p₀))≤B·p^(-2(r−1)(p₀−1))<B/2. Adding the larger-prime bounds still gives strict total failure <B. If p₀ is absent from k the previously bounded larger-prime sum suffices. If p₀ is the only active prime, there is only one failure event, and it is at most B.

For equality in the single-active-prime case, the other primes must be exactly the named p₁,…,p_(s−1), with exponents one to make their local J terms minimal. Also k=p₀: a larger power p₀^b would multiply every other source loss by p₀^(b−1). At p₀ itself clock exponent one gives no extra loss and every seam is admissible. By the local prime-power factor in Euler's proof the only further equality case is p₀=2 with exponent two, still k=2 and with the lower fiber nonempty (the seam's 2-primary coordinates killed by 2). These include clock 60 for the three-prime even case. No conclusion is made about arithmetic Riesel numbers.
