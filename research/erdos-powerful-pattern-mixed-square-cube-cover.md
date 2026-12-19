# The mixed square/cube powerful-pattern exponent is a two-layer cover

Extend the [fractional powerful-window exponent](https://github.com/eliottcassidy2000/math/blob/a3d6ad3918810c7ada2c5713e29a56d5316459a2/research/erdos367-935-powerful-pattern-fractional-cover-exponent.md) to arbitrarily overlapping square-part and cube-part tests. At site i write X_i=B₂(n+i)/B₃(n+i) and Y_i=B₃(n+i). Use any finite bank of constraints of the forms
```
∏_(i∈W) X_i Y_i ≥ T^a,    ∏_(i∈V) Y_i ≥ T^b.
```
Then in the limiting natural-density law their joint probability is T^(−η+o(1)), where η is the minimum of
```
Σ_i (u_i/2+2v_i/3)
```
over u_i,v_i≥0 with Σ_(i∈W)(u_i+v_i)≥a and Σ_(i∈V)v_i≥b on all named windows. No disjointness or interval restriction is required. The lower bound loses at most a fixed log power. For one shared window and thresholds T and T^λ, this gives η=1/2+λ/6 for λ≤1 and 2λ/3 for λ≥1, matching the [joint square/cube law](https://github.com/eliottcassidy2000/math/blob/eb5689cf389b580b201dd34e585e7d856b91019f/research/erdos367-935-simultaneous-square-cubic-moving-tail.md) at the power level.

**Upper bound.** The dual gives multipliers on windows such that the total induced exponent at each X_i is at most 1/2 and at each Y_i at most 2/3. Multiply them by 1−ε to obtain a finite joint moment. Indeed at p exceeding the offset diameter only one site can be marked. Its exact valuation-two atom costs O(p^−2) and is weighted by p^(2α), α<1/2; its valuations e≥3 have probability O(p^−e) and weight p^(eβ), β<2/3. Both local departures from 1 are summable. At finitely many small primes, at most one shifted valuation is unbounded while all others remain bounded in that branch, so the same moment is finite. Markov bounds the probability by a constant times T^(-(1−ε)η).

**Lower bound.** For an optimal primal cover, assign a different prime progression bank to each positive coordinate (site and layer). For u_i use primes in [T^(u_i/2),2T^(u_i/2)] and require valuation exactly two at the site; for v_i use primes in [T^(v_i/3),2T^(v_i/3)] and require exactly three. Different banks use disjoint primes, so under the independent-prime Haar model these layer events are mutually independent even at the same site. In a given bank, the probability of at least one mark is asymptotic to the sum of the corresponding p^−2(1−1/p) or p^−3(1−1/p); the fixed progression prime number theorem makes their orders T^(−u_i/2)/log T and T^(−2v_i/3)/log T. These marks meet every requested inequality, giving the matching power and a logarithmic lower loss.

This is a density law, not a bound on every starting integer or a solution to the main Erdős pointwise questions.