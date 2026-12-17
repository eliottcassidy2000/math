# Exact all-odd fresh arms at even Collatz cooling landings

**Restricted family and restricted reverse word.** For the shortcut Collatz map, start at n=2^k m−1 with m odd, then take k odd edges followed by enough halvings to include the first height drop. For each k this specifies infinitely many seeds: take 3^k m≡1 modulo 2 to the power of the required cooling length and then take m large. At any fixed k, all statements below are for sufficiently large positive lifts of that progression. This extends the [odd-cooling obstruction](https://github.com/eliottcassidy2000/math/blob/1879b7075c18679141eacf634d87860b56ae0e6f/research/collatz-shifted-square-third-cooling-live-square-dead-join.md); the reverse arms here consist entirely of odd edges and need not carry a square mark.

Let α=log₄(3/2), b=floor(kα), θ=kα−b. The last even-numbered cooling landing before the first drop is r=2b when b≥1. At any earlier even landing r=2(b−t)>0, a smaller source connected by an all-odd fresh arm exists exactly when
```
b ≡ t mod 3^floor((t+θ)/α),   0 ≤ t < b.
```
This is an arithmetic phase test, not just the existence of an odd predecessor.

## Exact valuation and height tests

The landing is y_r=(3^k m−1)/2^r. After j reverse odd edges the unique possible source satisfies x_j+1=(2/3)^j(y_r+1). For j≤k this is integral if and only if 3^j divides 2^r−1. All intermediate inverses are odd (the integer x_i+1 is even), and are positive on large lifts. The original final edge is even, so any nonempty odd arm is fresh. There is no longer integral all-odd arm: v₃(2^r−1)<k because r<k on this pre-drop range. At even r the valuation is 1+v₃(r/2), by factoring 4^(r/2)−1. For odd r it is zero.

The height comparison is exactly
```
x_j+1 = ((3/2)^(k−j)/2^r)(n+1) + (2/3)^j(1−2^(−r)).
```
The carry is positive. Thus eventual strict descent to x_j<n occurs iff j>(t+θ)/α, which gives the displayed congruence. The largest pre-drop cooling index is floor(2kα) on large lifts, since its coefficient is greater than 1 and the next one's is less than 1. The first all-odd part is strictly ascending. The fresh arm cannot have encountered an earlier orbit vertex before this meeting: that would force the main orbit to use its incompatible final odd edge or repeat a vertex before the first drop. This does not rule out joins using mixed reverse words when the test fails.

## Frequency in the run length k

For a fixed modulus M, (b mod M, θ) is uniform in the product of the M residues and [0,1), by irrational rotation of kα/M. The exponent α is irrational, since an equality between nonzero integer powers of 3 and 2 is impossible.

At t=0 the proportion is
```
(2/3)α + (2/9)(2α) + (2/27)(3α) + 1/27
= 4α/3 + 1/27 = 0.4270120375…
```
Here j=1,2,3 or ≥4 are the possible valuation classes, and 4α>1. At t=1 a new win requires b≡1 mod 3 and θ>α. On the three pieces separated at 5α−1 and 6α−1, it requires b≡1 modulo 81,243,729 respectively. This adds exactly (4α−1)/81+α/243+(2−6α)/729, so the final two even landings certify 0.4306497347… of run lengths. They genuinely differ: k=2220, b=649 has θ between α and 5α−1, so the last even landing r=1298 fails this all-odd test and r=1296 succeeds with five odd inverses. The exact coefficient checks for this fixture are 3^2219>2^3517 and 3^2215<2^3511.

All earlier even landings together add at most Σ_(t≥2)3^(−floor(t/α))≤1/702, so the density of the full all-odd certificate is between 0.4306497347… and 0.4320742362…. The density exists: for k≤K only O(log K) offsets can meet the valuation bound j≤1+log₃ b. Each tail congruence at offset t holds for O(K/3^floor(t/α)+1) run lengths, since b increases monotonically and each integer b occurs for boundedly many k. Summing past a fixed truncation and then letting that truncation increase justifies passing to the infinite union. These are densities of k, not densities of seeds, and no raw-square or general Collatz claim follows.
