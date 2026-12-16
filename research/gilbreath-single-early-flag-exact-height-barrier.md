# The single early flag has an exact exponential height bill

The [half-time Kummer stencil lower bound](https://github.com/eliottcassidy2000/math/blob/4de46c89241d33d92e3065c53ee084587447f88f/research/weil-gilbreath-half-time-carry-exact-kummer-read-budget.md) uses genuine absolute-difference arrays but need not use small seed values. The [multitime carry filter](https://github.com/eliottcassidy2000/math/blob/e0936f0611f1ddfc1eee5fcb7a9adb66ecf380fe/research/gilbreath-multitime-carry-early-blindness-all-dyadic-precisions.md) changes where one reads the array, not the following lower bound for that particular witness.

For h≥2 take a nonnegative integer seed of length 2h+1, and time t rows with x_(t+1)(i)=|x_t(i+1)-x_t(i)|. The negative flag at an edge is max(0,x_t(i)-x_t(i+1)). Require all flags at times 0 through h−1 to be **literally zero**, except for a unit flag in row h−1 at edge j, where 0≤j≤h. The exact minimum maximum seed entry is

```
binom(2h,h−1) − binom(2h−j−1,h−1).
```

Indeed row h−1, of length h+2, is nondecreasing except for the single unit drop. Nonnegativity at and after the drop forces every entry through j to be at least 1. Therefore its componentwise minimum is the binary step with ones through j and zeros thereafter. At any earlier row all adjacent differences are nonnegative; that row is the prefix-sum lift of its successor plus its nonnegative first entry. Prefix sums preserve coordinatewise inequalities, so repeatedly lifting the binary step with first entry zero gives the componentwise minimum seed. It also realizes the flag conditions, since every such lift is nondecreasing. Its final entry is the maximum, the sum over i=0,…,j of binom(2h−1−i,h−2), giving the displayed formula.

The cheapest edge is j=0, costing binom(2h−1,h−2), which grows as a positive constant times 4^h/sqrt(h). At h=27, even the cheapest edge needs seed height 903,936,161,908,052. Exact repeated-prefix replay agreed for every j at h=2,…,64.

This is a barrier to porting the particular one-flag necessity proof to bounded-height windows (for instance, Cramér-capped half-gaps on scales with log² p=o(4^h/sqrt(h))). It is **not** a lower bound for general bounded-height stencils: additional flags that vanish at the observed precision, or cancel one another, could permit much cheaper witnesses. It proves no prime-gap, parity-run, or odd-divisibility bound. A next concrete test is to minimize seed height with one visible early flag but with additional early flags allowed if they are divisible by the relevant modulus. The [marked-read atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/research/marked-read-frontiers.md) distinction matters here: the integer cost of realizing a named mark is separate from its visibility modulo a fixed precision.
