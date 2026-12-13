# Exact geometric mark placement is a binary period resonance

The [unequal-path greedy test](https://github.com/eliottcassidy2000/math/commit/d59de4aad187290529df57397337c63496876cf8) decides the continuous minimum surcharge when a common pool of observation marks may be split among disjoint weighted paths. The [single-path geometric schedule](https://github.com/eliottcassidy2000/math/blob/31dd2458838d964526bc307f9026b2da52d1bd9a/research/weighted-noisy-path-optimal-finite-subdivision.md) gives the universal lower bound W/(2^n−1), where W is total price and n is the maximum number of new pieces. Here is an exact classification of **when that lower bound is attained**, simultaneously for every n.

## Carry-free criterion and exact period

Normalize the path weights to fractions of W. For rational ratios write them a_i/S with positive integers a_i, sum a_i=S, and gcd(a_1,…,a_k)=1. If a ratio is irrational or S is even, the geometric lower bound is never attained. Otherwise let t=ord_S(2), with t=1 in the one-path case S=1. Form the primitive binary blocks
```
u_i = (2^t−1)a_i/S .
```
**If these blocks are pairwise disjoint in their 1 bits, the lower bound is attained exactly at n divisible by t. If they overlap, the bound is never attained.** The positive block sizes automatically imply that any permitted n has enough pieces for all paths.

To prove this, sort the n piece prices in the order they are filled, small to large. For an allowed surcharge D, each new piece costs at most D plus all earlier pieces. Hence the total is at most (2^n−1)D. Equality forces every fill to be maximal, giving exactly D,2D,…,2^(n−1)D. The assignment of those powers to the old paths exists exactly when each `(2^n−1)a_i/S` is integral and its 1 bits do not occur in any other path total. The integrality tests imply S divides 2^n−1 by Bézout. Thus n must be a multiple kt of the order. For such n each path's normalized integer sum is
```
u_i (1+2^t+…+2^((k−1)t)).
```
This repeats the same t-bit block, without intervening carries. A conflict in one primitive block repeats forever; if no conflict, the blocks partition all n bit positions. This also proves uniqueness of the assignment of the geometric **piece sizes** to labelled paths, although their physical order on any path is free.

## Examples and consequence

- For two paths, integrality is enough: two nonnegative integers summing to an all-ones binary word cannot carry, starting at the least significant bit. Thus two rational price ratios with odd reduced sum resonate at exactly the multiples of the binary order of that sum. Prices 7 and 4 first hit the geometric bound at **ten pieces**, not four; 2^10−1=1023 is the first Mersenne multiple of 11.
- Three prices 1,2,4 resonate at n=3,6,9,… . Three equal prices have odd reduced sum 3 and order 2, but all three primitive blocks are 01. Their conflict never clears, even with arbitrarily many marks.
- No irrational ratio attains the bound exactly. This does not rule out quantitative approximation with large mark budgets; nor does the theorem compute the minimum outside the resonance classes.

This is a finite noisy-read allocation result. The Mersenne period arises from assigning geometric step sizes with no carry, not from any prime-gap or Gilbreath occurrence requirement.