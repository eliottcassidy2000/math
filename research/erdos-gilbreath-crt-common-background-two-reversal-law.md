# Any fixed CRT trade can reverse at most twice as the common background grows

Keep two traded banks fixed (no requirement that their masses agree), and append any sequence of common fresh weights, each between 0 and 1/4. Ignore exact ties when counting a sign reversal. The relative score of the two banks can reverse **at most twice**, regardless of the sizes, ordering, or number of common weights. The bound is attained by an [actual pure quartic shifted-prime trade](https://github.com/eliottcassidy2000/math/blob/8a208059c5a1c64ee5fa2d77c3693957384a97b2/research/erdos-gilbreath-crt-pure-quartic-shifted-prime-trade.md). This differs from comparing unrelated backgrounds of the same mass: the growing backgrounds here are nested.

## Exact slope clock

With products Q_j for the shared background, the trade score difference is
```text
Q1 (a + b R + c H),   R=Q2/Q1, H=Q4/Q1,
```
where a,b,c are the three fixed signed differences of the traded products. Append x and set u=x/(1−x)>0. Then R is multiplied by 1−u and H by 1−3u. In particular the secant slope on this step is exactly
```text
(H_new−H)/(R_new−R) = 3H/R.
```
And H/R strictly decreases from step to step, since its multiplier is (1−3u)/(1−u)<1. Thus H as a piecewise linear function of the horizontal coordinate R is strictly convex (the sequence travels from right to left). So the normalized difference is convex if c>0, concave if c<0, or affine if c=0. A convex or concave function on an interval cannot alternate strict signs three times. The coefficient of the successive R-increment is b+3c H/R, exhibiting the unique possible change of the step's sign directly. This argument does not require an expansion or equal-mass trades.

## Actual attainment, including the second reversal

Use the genuine pure quartic pair from the linked certificate. Its nonzero signed score is a constant times the normalized quartic coefficient
```text
4 − 64R + 256H.
```
At the empty background this is 196>0. Take an increasing enumeration of all background primes at least 389 excluding the eight trade primes. Their weights x=1/(p−27) are at most 1/64, and their sum diverges. At the first cutoff with background mass at least log(100/42), the overshoot is at most 1/64. Consequently q=exp(−mass) lies in [0.4,0.43]. The same product estimate as in the quartic certificate gives
```text
(4−64R+256H)/4 <= 1 − (384/25)q + 64q³ < 0
```
throughout that interval. Finally, R and H tend to zero by reciprocal-sum divergence and their factor bounds, so the normalized coefficient returns to positive. Hence there are exactly two reversals for this sequence of actual common primes, one before the crossover and one later. The late reversal is not a claim about another optimizer crossing.

This abstracts the recent [crossed-triple reversal on genuine backgrounds](https://github.com/eliottcassidy2000/math/blob/1ed5ddd672d2d916f687bbaa7d06c6f93f5aa61f/research/gauss-gilbreath-crt-six-prime-background-reversal.md) and [pure-quartic reversal](https://github.com/eliottcassidy2000/math/blob/c79bb1d6977166f4905d8e94dd8c10c0894f20c5/research/riemann-gilbreath-crt-pure-quartic-prime-reversal.md). It concerns relative CRT scores, not competing optimal prefixes, consecutive-prime windows, or the prime-2 wall.
