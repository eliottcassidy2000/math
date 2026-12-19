# The fair aperiodic Rule 150 center is not pairwise fair

For the Rule 150 seed with ones at 1, 2, and 5, take the stationary center bit z(t) and its sign s(t)=(-1)^z(t). The [residue-clock classification](https://github.com/eliottcassidy2000/abstract-structures/blob/ebdebb4926d2ecb44e0004b1894abc2b1e587c3d/abstract-concepts/rule150-stationary-center-aperiodicity-and-exact-balance.md) proves balance and aperiodicity. It also gives the *complete two-point law*: the average of s(t)s(t+h) is not generally zero. The lag-two correlation is −1/3, lag eight is +1/3, and correlation along h=8·2^j tends to one. All lags congruent to 1 or 7 modulo 8 have zero correlation. Exact balance, aperiodicity, and even exact lag-one fairness do not establish normality.

## Valuation clock

Put σ(n)=(-1)^v₂(n+1) for nonnegative n. Its mean is 1/3 by summing the alternating geometric series. Define H(q) to be the mean of σ(n)σ(n+q); H(0)=1. For q>0 put j=v₂(q). If n+1 is not a multiple of 2^j the two valuations agree. On the remaining proportion 2^(-j), the arguments scaled by 2^j differ by an odd number. Exactly one is odd, and the even one has valuation k≥1 with conditional frequency 2^(-k). Thus the conditional product mean is Σ_(k≥1)(−1)^k 2^(-k)=−1/3, giving H(q)=1−4/(3·2^j).

## Exact lag formula

Write h=8q+d, 0≤d<8. The clock code for z on the eight residues is [0,1,1,3,0,2,2,3], encoding A_r+2B_r for z(8n+r)=A_r XOR B_r·(v₂(n+1) mod 2). Advancing by h moves r to (r+d) mod 8 and the quotient clock by q plus one if r+d≥8. For each pair of residues multiply the sign (-1)^(A_r+A_(r+d mod 8)) by 1, 1/3, or H of the shifted quotient lag, according as zero, one, or both B flags are 1. All the limits therefore exist. Summing the eight contributions gives C(h)=(a_d+b_d H(q)+c_d H(q+1))/24, with rows (a,b,c):
 
```
 0: (12,  12,  0)
 1: ( 0,   0,  0)
 2: (-2,  -6,  0)
 3: (-5,  -3,  0)
 4: ( 2,   3,  3)
 5: (-5,   0, -3)
 6: (-2,   0, -6)
 7: ( 0,   0,  0)
```

In particular the mismatch frequency at separation 8·2^j is 1/(3·2^j). With both marginals exactly fair, the pair frequencies at lag two are 1/6 each for 00 and 11, and 1/3 each for 01 and 10. This obstruction concerns a public fixed finite illustrative seed of an additive rule, not Rule 30 or prime-gap inputs. Direct Rule 150 rows matched the clock through t=1199, and finite averages over 262144 sites at all 513 lags up to 512 matched the formulas within 0.000021; the valuation calculation proves the limits.
