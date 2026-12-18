# Seven slots carry an octal digit on one Pollock moment fiber

The [cube-bit construction](https://github.com/eliottcassidy2000/math/blob/62a2e225b87e5ef36c52a6a87d3c3b5f9734c2eb/research/pollock-fixed-two-moment-cube-root-bit-bank.md) uses four slots per bit. The [fixed-slot bound](https://github.com/eliottcassidy2000/math/blob/853c2e16af08ea18fada1beda302bab9ec4eabcc/research/pollock-fixed-moment-fiber-slot-and-parity-obstruction.md) shows why an entire cube-root-height interval cannot fit in five slots. Here is a compression of the reusable digit: seven slots instead of twelve for three bits. It uses a common index sum and squared sum and realizes a genuine interval, not only residues.

Take these rows in order; they give J=4143,...,4153 for F(x)=(x³−x)/6:
```
[2,4,9,12,12,19,24]
[3,5,7,8,17,19,23]
[2,4,10,10,13,19,24]
[1,7,9,9,12,21,23]
[1,8,8,8,14,19,24]
[1,5,9,13,13,16,25]
[3,6,6,8,16,21,22]
[4,5,5,9,17,19,23]
[4,4,7,8,16,21,22]
[3,3,9,11,13,19,24]
[2,5,8,11,12,22,22]
```
The common S is 82, and the common Q is 1326. Direct summation checks every row. Use the first eight as digit choices. On the j-th rung multiply every index by 2^j. The difference in J between any two options is multiplied by 8^j, because the linear term cancels at fixed S. The first and second moments remain constant on that rung. Concatenating any choices across k rungs now gives an interval of 8^k consecutive values at identical moments, with 7k positive summands and total index 82(2^k−1). The sum of squares is 1326(4^k−1)/3. The same lists give exact progressions for all five figurate shapes via the moment dictionary. This is not fixed-budget Pollock coverage.

More generally a verified fixed-moment block of at least d³ consecutive totals can be used as one base-d³ digit, with index scale d^j at rung j. The relevant efficiency is slots per log₂(d³), not merely longest interval inside one small box. This is a way to reuse the same physical indices across three binary choices.
