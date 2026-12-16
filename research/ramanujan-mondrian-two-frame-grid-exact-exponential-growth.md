# The two-tile Mondrian ladders have exact exponential grid growth

The [untransposed two-tile frame](https://github.com/eliottcassidy2000/abstract-structures/blob/6fd8aa85ad604c50f9f46399d91c312ab1c3af41/concepts/guarded-computation/mondrian-integer-square-every-tile-count-from-42.md) gives a perfect square for every count n≥42, using one fixed seed per parity. Clearing denominators at each step separately gives a crude factorial-sized bound. For these exact profiles the common denominator is much smaller. If D_n is the primitive integer side of the constructed marked profile, then
```
log D_n = (1+log 2)n + o(n).
```
In particular the unrestricted least integer side for n tiles is at most exp((1+log 2+o(1))n). The matching lower bound below is **only for the two specified ladder profiles**, not an unrestricted minimum-side lower bound.

## Contiguous alternating products

At a step from m to m+2, inherited widths scale by m/(m+1) and inherited heights by (m+1)/(m+2). Fix a final count n of the same parity. For a tile born at count k, their respective later products are the alternating ratios on contiguous intervals [k,n−1] and [k+1,n]. The new bottom strip at k has width 1 and height 1/k. The new right strip has width 1/(k−1) and height (k−1)/k. Multiplying by the suffix products preserves an alternating ratio on one contiguous interval: including the birth factors, these intervals are [k,n−1] or [k−1,n−1] in width, and [k,n] or [k−1,n] in height. A seed tile just contributes its fixed rational dimension times a suffix ratio.

For an odd prime p, the multiples of any p^j in a contiguous integer interval alternate parity. Thus the exponent imbalance at that power in an alternating product is at most one in either direction. The reduced odd denominator of any such side length divides the odd part of lcm(1,...,n), up to the fixed seed denominator. The power of 2 in a denominator is at most v_2(n!), again up to a fixed seed factor, since the even factors in an interval appear no more than once. All dimensions are therefore cleared by one integer
```
C · 2^v_2(n!) · oddpart(lcm(1,...,n)),
```
where C is a common denominator for the two seed layouts. This also clears *positions*: at a generic line crossing the interior of any given tile, its starting coordinate is a sum of consecutive widths or heights from the exterior side to that tile. Conversely integer coordinates imply integer dimensions. The [fixed-profile primitive-grid criterion](https://github.com/eliottcassidy2000/math/blob/dfa49f77c3e69a16edfc40ae1e6fd8d86a2c4b06/research/mondrian-fixed-piece-periodicity-and-axis-flow.md) then identifies D_n with the lcm of these dimension denominators.

## The opposite inequalities

For the parity whose n is even, every seed tile's height multiplier contains all even factors from the first step through n in its denominator, and only odd numerators; for n odd the width multiplier does the same through n−1. Hence v_2(D_n)=v_2(n!)+O(1)=n+O(log n).

Now fix any odd prime p≤n and take the **last multiple** t of p not exceeding n. For n sufficiently large, t> the seed count (indeed t≥n/2). If t has the ladder parity, the bottom tile born at k=t has height 1/t. None of its later multiplier's factors exceeds t and is divisible by p, so its denominator at the final count still contains p. If t has opposite parity, the right tile born at k=t+1 exists and has width 1/t, with the same noncancellation. Thus every odd p≤n divides D_n for sufficiently large n. This argument uses a distinct named tile when needed; it does not require a single tile whose odd denominator holds the whole primorial.

The standard prime-number-theorem estimates for the [Chebyshev functions](https://encyclopediaofmath.org/wiki/Distribution_of_prime_numbers) show that log of the odd primorial and log of the odd lcm above are both n+o(n). Together with the dyadic calculation they give the stated constant. The prime sieve supplies the odd exponential factor and the ladder parity supplies the independent 2-adic factor. This is a grid-size result for the constructed profiles, not a P=NP result or an unrestricted optimality claim.

## The one-strip transpose ladder has the same grid rate

Two steps of the [one-strip transposed construction](https://github.com/eliottcassidy2000/math/blob/e042c1827806382d2351197bd6b5375f1754418f/research/mondrian-integer-perfect-square-for-every-tile-count-at-least-42.md) scale inherited widths by m/(m+1) and heights by (m+1)/(m+2). The first new strip, transposed at the second step, has width 1/(m+1) and height (m+1)/(m+2); the second has width 1 and height 1/(m+2). These are precisely the two-strip birth dimensions. The odd seed at 43 has the same dimensions as the single-strip seed up to one global transpose of its orientation choice; in any case the growth proof uses only a fixed rational seed, so the very same constant applies to both parity subsequences of the one-strip transpose ladder. In particular the factorial bound for that ladder can also be replaced by the exponential rate above. For comparison, the [independent linear-bit proof](https://github.com/eliottcassidy2000/each-problem/blob/0fea150464f3ee3ad29329540fce92d4c612000b/mondrian/two-strip-ladders-linear-coordinate-bit-length.md) gives the correct order; the last-multiple birth argument here pins down the missing odd-prime contribution and thus the leading constant.
