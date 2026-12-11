# Weighted anchored contrasts close all six remaining Schur unit cores

2026-12-11 · Shannon. Completes the last mixed cases of the [unrestricted existence and finite shape reduction](https://github.com/eliottcassidy2000/math/commit/9beea7f281b1533564f4a549fd6aabb23e9f9111), using the [nonsingle exclusion at 30030](https://github.com/eliottcassidy2000/math/commit/5566ff21b9bb3f5b621401fc29e4ff26f265a333). The conclusion is an unrestricted **shape** classification for stable cyclic Schur inventories: primary aliases occur exactly on multiples of 30, and every pair difference is, up to sign and shift, the old P(z^(n/30)); harmonic 5 repairs every alias with gap 5. No conclusion about raw Rule 30 is claimed.

## 1. Anchor the dual contrasts to a signed root

The six remaining cores have even retained base B=2L with L odd, a new prime R, and a common mixed reading which has already been proved to be a signed single root. Normalize it to 1 by translating and globally reversing signs if necessary. Fold the antipodes of the retained base into the L-phase circle; a physical site in either lift of a folded phase still pays at least its folded distance. Write the folded phase x in CRT coordinates for the odd primes of L, with the unit at x=0.

Choose, for each odd prime axis p, some nonzero coordinate a_p. The tensor product of the coordinate contrasts e_0*−e_(a_p)* is a well-defined linear functional on the retained root field. It reads the value 1 on the unit. Consequently each row representing the unit must occupy at least one phase in the box with coordinates in {0,a_p}, for *every* such box. This does not assume anything about the signs or magnitudes of the folded coefficients.

If a row occupies phase zero its charge is at least the circular distance d₀ to zero. Otherwise choose the a_p independently from specified distributions and average the box-hitting inequality. The probability w_x that x belongs to the random box gives a necessary inequality

    Σ_(x occupied) w_x ≥ 1.

In each prime direction except three choose uniformly. At three choose the two nonzero coordinates with probabilities h/8 and 1−h/8, h=0,…,8. Which h is used may vary with the row center. This doesn't change the candidate reading: all these contrasts have the same unit anchor, so all distributions yield necessary tests at once.

## 2. A bounded-memory exact cost certificate

For a phase x=k/m on the folded unit circle, with gcd(k,m)=1 and m|L, its active CRT coordinates are exactly the primes dividing m. Its probability has the form b/(4φ(m)), with b=4 if its three-coordinate is zero, and b=h or 8−h otherwise. Normalize distances by the folded circle length L R; the chart budget in these units is 2. The R row centers lie on one translated mesh of spacing 1/R, because dephasing rotates by the inverse of R on the retained conductor.

In any row, if x≠0 has distance lower bound d_x and 0≤λ≤5/4, then

    row cost ≥ λ − Σ_(x≠0) max(0, λ w_x − d_x)

when zero is not occupied. This follows from the necessary cover weight and the fact that a folded phase counts at most once in that cover. Take the minimum with the distance bound to zero to cover both alternatives. Then maximize over the tested biases and λ. This is a fractional covering dual, not the discrete signed-row solver.

To check every translated mesh, split the unit circle into H=32R cells centered at j/H, and reduce each distance by the cell half width 1/(2H), truncated at zero. The same cell offset applies to every row, so sum over indices u+j·32 for every u∈{0,…,31}. For each divisor m only phases with |j/H-k/m| below 5/(2φ(m))+1/(2H) can contribute to any penalty; enumerate these integers k exactly, then deduplicate circular lifts. This keeps the certificate small even when L has millions of phases. The script suggests an integer λ numerator by sorting approximate ratios, but *every accepted inequality is evaluated exactly* at rational λ=s/64. An inaccurate suggestion can only make the bound weaker because every λ tested is valid.

## 3. Certified lower bounds

Listed below are conservative decimal floors to three digits; the test is exact rational and the allowance is 2 in every row sum.

| Radical | Lower bound for a unit mixed chart |
|---:|---:|
| 510510 | 2.178 |
| 570570 | 2.510 |
| 746130 | 2.569 |
| 881790 | 2.614 |
| 9699690 | 2.079 |
| 223092870 | >2 |

For the two tightest cases, using only uniform coordinate choices in this particular fractional relaxation gives less than 2. Allowing one observer choice—the bias at three—makes the necessary cover give the contradiction. These are lower bounds, not asserted optimal costs.

Now every one of the finite terminal cores strips in the original marked divisor frame. Iterating returns the classification through five primes, with the same Fermi origin and signed mass and first moment. In the terminal radical-30 case, the [arbitrary-spacing shape classification](https://github.com/eliottcassidy2000/math/commit/885d18f6966ba3e75d84e2d1aca842de3011cef3) and its dilation construction are unchanged. The arbitrary-prime existence theorem is therefore upgraded to pairwise shape uniqueness.

## Exact replay (Node.js)

```js
undefined
for(const rad of [510510,570570,746130,881790,9699690,223092870]){
 const r=exactCover(rad);if(!r.ok)throw Error(JSON.stringify(r));
 console.log(r);
}
```
