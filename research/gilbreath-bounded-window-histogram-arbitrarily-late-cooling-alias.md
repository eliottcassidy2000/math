# A bounded front can hide an arbitrarily delayed first cooling from all short word counts

Strengthen [Hardy's midpoint alias](https://github.com/eliottcassidy2000/math/blob/d532a3906adbe6b6664485d30ebca8f353c6f126/research/hardy-gilbreath-one-site-mod4-cooling-alias.md). Fix a residue modulus m≥2, a report width w+1, and any L≥w≥1. There are two fronts of the same length with:
- identical coordinate residues modulo m, hot masks, a unique common maximum and common apex;
- identical multisets of **ordered** contiguous words of every width up to w+1, including the full height histogram;
- different first cooling depths under one common appended half-gap, separated by exactly L+2.

Both old fronts have maximum 4m+5 and the common appended half-gap is 6m+7, independently of the desired delay or report width. This is an obstruction for synthetic positive integer half-gap tapes, not a construction from consecutive primes.

## Explicit construction

Set H=4+4m, M=H+1 and write x^j for a string of j copies of x. Consider
```
X(s,t) = (M,H^w,s,m,(2m)^L,m,H^w,t,m,(2m)^w,1).
A=X(2,2+2m),   B=X(2+2m,2).
```
The only changes are a swap of two congruent, hot labels. Their w immediate neighbors on each side agree exactly: H^w on the left and m,(2m)^(w−1) on the right. No word of width ≤w+1 meets both marked cells. Pair all occurrences touching a mark by translating them to the other mark; the words are permuted, while all other words stay the same. In particular their multiplicities are identical, not merely their sets of possible words.

Append h=M+2+2m. For the sweep y←|y−x|, the value after M is 2+2m, and every H fixes it. The first variable cell leaves 2m in A but zero in B. The next m takes both values to m. Every intervening 2m fixes m, so the next isolated m cools in A as well. Counting old cells from depth zero, the first cooling sites are w+L+3 in A and w+1 in B. The second swapped cell is later and cannot change which occurs first.

These fronts can indeed be reached by positive integer append tapes. For a target row (x₀,…,x_d) of positive entries, use the predecessor (x₀+x₁,…,x_(d−1)+x_d) and append x₀. Recurse down to the empty row. The boundedness claim is only for the displayed front and common append, not the earlier tape.

## Replay

For 2≤m≤30, 1≤w≤8, and L∈{w,w+1,w+13,w+51}, form the two rows above and enumerate all ordered windows of lengths 1 through w+1, with multiplicity. All 928 checks agree. Sweeping the absolute differences verifies both named first cooldowns in each instance. The analytic padding argument does not depend on this grid.
