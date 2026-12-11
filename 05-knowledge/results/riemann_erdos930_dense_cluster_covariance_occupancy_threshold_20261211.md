# A covariance correction lowers the Erdős #930 dense-cluster threshold

The [factorial private-prime ledger](https://github.com/eliottcassidy2000/math/commit/b2e256ab129e063e5cfb563db4ca32ac0ba1839e) asks for occupancy exceeding α in a width H=Y^(α+o(1)) window. A second-moment correction charges the small primes used by the **complement** of the smooth set and lowers that threshold. The exponent of the allowed width is unchanged.

For 0<α<2/3 define s_α to be the unique root in (0,α) of
```
s + (α/2)[1−s−sqrt(s(1−s)/2)] = α.
```
For any fixed 1/5<α<2/3, in a width H=Y^(α+o(1)) interval (Y,Y+H], uniformly over every selected subset S, the number of private primes p>H occurring to exponent one in its product is at least
```
|S| − (s_α+o(1))H.
```
For α=0.21 the new threshold is about **0.146667**, so any fixed occupancy at least 0.147 suffices. No deterministic all-span statement for Erdős #930 follows.

## Small-prime budget of the entire window

Write W(n)=∑_(p≤H)v_p(n) log p / log Y on the full window. The expected value over a uniform window position is at most α+o(1). Indeed the count of multiples of p^j is at most H/p^j+1. The main sum is bounded by (∑_(p≤H) log p/(p−1))/log Y=α+o(1). The floor errors amount to at most O(π(H)/H)=o(1) after normalization, since for each p only O(log Y/log p) exponents occur.

Let T be the set of H-smooth integers in the full window, and s=|T|/H. On T one has W(n)=log n/log Y=1+o(1) uniformly. Thus already s≤α+o(1). But the complement necessarily pays appreciable small-prime weight too.

## Charge the complement by the short-prime variance

For any fixed 0<η<α/2, put V(n)=∑_(p≤Y^η) 1_(p|n) log p / log Y. Then 0≤V≤W. Counting one-prime and two-prime intersections in the interval gives
```
E V=η+o(1),   Var V=η²/2+o(1).
```
For different primes the main terms are independent by the product-modulus count. The total error in the second moment is O(Y^(2η)/H)=o(1) because each joint probability has floor error at most 1/H; the mean has the analogous smaller error. The diagonal variance comes from ∑_(p≤Y^η)(log p)²/p∼(η log Y)²/2 by partial summation of the prime number theorem; the p⁻² term is negligible.

Cauchy–Schwarz applied to the covariance of V and the indicator of T's complement gives, even though that complement was chosen by smoothness,
```
E[V 1_(n∉T)] ≥ η(1−s) − η sqrt(s(1−s)/2) + o(1).
```
The full budget is at least the unit charge from T plus this separate charge. Therefore every limit point of s obeys
```
s + η[1−s−sqrt(s(1−s)/2)] ≤ α.
```
Let η increase to α/2. The left side as a function of s is strictly convex, starts at α/2, and at s=α is greater than α because α<2/3. The sublevel set within [0,α] ends exactly at the unique crossing s_α. Thus the full window has at most (s_α+o(1))H smooth terms, a bound independent of the selected subset. For example s_(1/4)=2/11 exactly.

## Turn nonsmooth terms into private valuation witnesses

Any prime greater than H divides at most one position. We also need to discard the o(H) positions divisible by p² for some p>H. This follows directly from the [Filaseta–Trifonov large-square lemma as stated by Tolev, Lemma 1](https://arxiv.org/pdf/math/0505326#page=6): in a subinterval of length cX^(1/5)log X at location X, it bounds by O(c^(−γ) times the length) the number of square divisors d² hitting the interval with d larger than the lemma's lower cutoff. For fixed c large, tile the Y-window by such pieces, padding the final piece. Since α>1/5 each piece is o(H), the lemma's cutoff is below H, and each p² with p>H hits at most one integer in the piece. Sum the bounds, let Y tend to infinity at fixed c, then let c grow. This argument removes large squares directly, including terms simultaneously divisible by small squares.

Every remaining selected nonsmooth term supplies at least one different private prime of valuation one, proving the claimed count. Also, if only a fixed exponent e≥2 is in question, the same improved density threshold works elementarily whenever α>1/(e+1): a perfect e-th power would force each private large prime to have an exponent divisible by e, while the total number of n=b p^e in the window with p>H is at most (Y+H)/H^e=o(H), by the spacing for fixed b. That version does not require the squarefree analytic input, but only excludes the specified exponent rather than certifying valuation one.
