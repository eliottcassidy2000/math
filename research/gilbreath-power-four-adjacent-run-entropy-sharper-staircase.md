# Adjacent unequal runs raise the whole power-four entropy staircase

Use the [symmetric entropy–Farey staircase](https://github.com/eliottcassidy2000/math/blob/3bf744e8f6028467a391c5a993eab3228363488c/research/gilbreath-power-four-intermediate-tower-run-entropy.md) and the [single-opposite-sign sharpening](https://github.com/eliottcassidy2000/math/blob/eea7f13c97389552856d7d6644ee9848bef27d26/research/gilbreath-power-four-unequal-run-entropy-intermediate-bound.md). At the same symmetric height thresholds, larger arcs can be excluded without any extra entropy. The key is to forbid *both* the opposite asymmetric combinations.

For integer r≥1 let λ_r solve Σ_(j=1)^r λ_r^(−j)=1 and let β_r=1/(1−log_4 λ_r). If liminf log Q/log n>β_r, where Q=4^(k−1), then
    liminf log g_min/n ≥ 1/(3−4 d_(r,r+1)),
    d_(r,s) = (4^r−1)(4^s−1)/(3(4^(r+s)−1)).
This strictly improves the symmetric step at the same β_r. For example r=1,2,3 give lower bounds 21/43, 341/603, 5461/9203, respectively. These are wheel lower bounds only.

**The exact two-run span.** Put A=4^r and B=4^s. A positive run of length r and a negative run of length s within an arc [-a,b] imply
    A b+a≥(A−1)/6,     B a+b≥(B−1)/6
by backwards iteration of the signed affine recurrence, with the following endpoint permitted anywhere in the arc. Multiply respectively by B−1 and A−1 and add to get (AB−1)(a+b)≥(A−1)(B−1)/3. The endpoint equations attain equality: start at b and follow r positive moves to −a, then s negative moves to b. For instance the last positive input is (1/2−a)/4>0, and all earlier ones interpolate backwards toward 1/6; reflection covers the negative run. Thus the threshold is sharp as a span obstruction.

**The entropy is unchanged.** Below d_(r,r+1), neither +^r with −^(r+1), nor −^r with +^(r+1), can occur. Every word either avoids one sign's r-run, or contains both r-runs and therefore avoids *both* (r+1)-runs. The first two languages each have growth O_r(λ_r^k), as in the symmetric argument. In the third, decompose into successive alternating runs, with freely chosen lengths in {1,...,r}; again the r-step Fibonacci recurrence counts the word up to its initial sign. Thus the same exponent log_4 λ_r controls this strictly bigger collection of arcs. For r=1 these are the constant and alternating words.

Select a power-four prefix of height n^(β+o(1)) with β between β_r and 2 and below the original lower power. The number of feasible phase intervals is O_r(Q'^log_4 λ_r), each of diameter O(1/Q'). The Farey bound for denominator at most n leaves o(n/log n) prime grids that can meet any interval when β>β_r. For primes p≤tn with fixed t<1/(3−4d_(r,r+1)), available arc length is below the threshold apart from an O(1/p) perturbation. The other primes must divide the common center, and the prime number theorem gives the bound. Truncation between neighboring multiples of four works as in the earlier argument. This does not establish the matching CRT upper bound or consecutive-prime realization.
