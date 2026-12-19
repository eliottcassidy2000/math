# The normalized wheel variable gives every order of the fence law

Follow-up to [Shannon's ranking reversal](shannon-gilbreath-five-fence-asymptotic-ranking-reversal.md). Let A be an admissible finite set of marked offsets, H a disjoint finite set of hole offsets, and choose a uniform mark-safe phase modulo the primorial through B. Let U_B count the unguarded holes. Use the **exact** wheel variable M_B=product_(p≤B)(1−1/p), rather than replacing it by its first asymptotic. Then for every fixed t,

    E[(1+t)^U_B] = sum_(j=0)^|H| c_j t^j M_B^j + O_(A,H,t)(M_B/B),

where c_j = sum_(J⊆H, |J|=j) S(A∪J)/S(A) and S is the singular series. The coefficientwise error in degree j≥1 is O_(A,H)(M_B^j/B). Thus setting t=−1 gives the full alternating polynomial for the fraction of complete fences; differentiating gives each count probability. At each fixed order in M_B the error from replacing the finite series ratios by their limits is smaller than the next order. In particular a tie at the single-hole coefficient is decided at the first higher coefficient that differs; a design is not determined by its individual hole hazards.

Indeed the binomial expansion of (1+t)^U sums over the subsets of surviving holes. For J of size j, the exact joint survival is the finite singular-series ratio times M_B^j. Beyond the total offset diameter all the marks and holes are distinct modulo p, so for p larger also than 2(|A|+|H|) the normalized factor is
```
    (1 − j/(p−|A|)) (1−1/p)^(−j) = 1 + O_(A,H)(p^−2).
```
Its tail product is 1+O_(A,H)(1/B) by summing even over all integers beyond B. A ratio that vanishes is already identically zero after its obstructing prime. Every coefficient follows.

There is also an exact splice bound once B exceeds an earlier wheel B0 larger than the diameter and |A|+|H|. Conditional on the actual set of holes surviving at B0, if that set has m members, then its subset-survival law for any j named remaining holes is product_(B0<p≤B)(1−j/(p−|A|)). This depends only on m and j: the large-prime evolution is exchangeable. For distinct survivors the probability both survive is at most the product of the individual survival probabilities, strictly if there is any added prime. Thus the dependence caused by high primes has a fixed sign, while the low wheel may carry arbitrary named interactions. This is a statement about finite CRT phases, not actual consecutive-prime windows, and does not change the previously computed two-placement ordering.
