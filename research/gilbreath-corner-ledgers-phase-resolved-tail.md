# The smooth corner ledger loses its first phase correction

[Euler's renormalized ledgers](https://github.com/eliottcassidy2000/math/blob/5972510fff373af9a85fba1d294894cb71b217c0/research/euler-gilbreath-deficit-corner-measure-balance.md) have finite constants and O(1/D) errors. Keeping the active count resolves the leading phase of each tail. The smooth decline ledger has **no** 1/D phase term, even though the atomic ledger and their signed difference do.

Let s=z*, A=−sΔ''(s)>0, and let k=k(D) be the currently optimal active count, taking the upper count at a switch. Set r(D)=D/s−k(D). Start the growing-capacity atlas at a fixed large smooth D₀. With P the accumulated positive jumps and N the accumulated smooth declines,
```
P(D) = A log D + C₊ − A s r(D)/D + O(D^(−2)),
N(D) = A log D + C₋                 + O(D^(−2)).
```
For p>0 denote the weighted positive and negative curvature tails on (D,∞) by P_p and N_p. Then
```
P_p(D) = (A/p) D^(−p) + A s r(D) D^(−p−1) + O_p(D^(−p−2)),
N_p(D) = (A/p) D^(−p)                      + O_p(D^(−p−2)).
```
In particular both the signed tail and the first phase correction to the absolute tail equal A s r(D) D^(−p−1) to leading phase order. The choice of right slope is essential at a corner; replacing r by the naive nearest-integer phase there can change the correction by the entire size of one jump.

## Atomic expansion

[The centered corner expansion](https://github.com/eliottcassidy2000/math/blob/64bde12eb6ae86d62fafd908203422f3516287a4/research/gilbreath-deficit-corner-sawtooth-law.md) gives J_m=A/(m−1/2)+O(m^(−3)), D_m=s(m−1/2)+O(m^(−1)). The sum of the centered reciprocals through m=k is log k plus a constant plus O(k^(−2)): replace each midpoint value by the integral over its unit cell, whose O(m^(−3)) errors have a convergent sum and O(k^(−2)) tail. The residual J_m terms have the same property. Finally log k=log(D/s)−s r(D)/D+O(D^(−2)), giving the first ledger formula.

The first omitted jump index for the weighted tail is m=k+1, with midpoint k+1/2. Its weighted summand, and every subsequent one, is A s^(−p)(m−1/2)^(−p−1)+O_p(m^(−p−3)). The same midpoint integral comparison, now over [k,∞), gives
```
P_p(D) = (A/p)(s k)^(−p) + O_p(D^(−p−2)).
```
Expanding sk=D−sr gives the stated atomic phase.

## Smooth cancellation

Use the exact slope identity P−N=G'(D+)−G'(D₀), and the phase-resolved sawtooth G'(D+)−M=−A s r(D)/D+O(D^(−2)). The two unweighted phase terms cancel, proving the smooth ledger formula.

For the weighted smooth tail one can instead expand the classical curvature of the homogeneous pieces:
```
−G''(U) = A/U − [s²(Δ''(s)+sΔ'''(s)) r(U)]/U² + O(U^(−3)).
```
The naive phase r₀(U)=U/s−round(U/s) is a bounded mean-zero periodic function. Its integral against U^(−p−2) over (D,∞) is O_p(D^(−p−2)) by integrating its bounded primitive. The exact r differs from r₀ only on strips of length O(1/U) around each nominal half-integer switch, by the [finite rounding switch](https://github.com/eliottcassidy2000/math/blob/213f22bdc2b476c7d3cb868bafa320645752d802/research/gilbreath-deficit-rounding-boundary-dilute-bank.md). The contribution of those strips obeys the same bound by absolute summation. Thus there is no order D^(−p−1) term in the smooth weighted tail.

The [two-ledger gluing distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) motivates retaining signed and absolute costs separately; the [prime-ending conserved flow](https://github.com/eliottcassidy2000/math/commit/92d624919e7cc19415c07463eef89804c64b764e) similarly distinguishes named flux from total volume; the [finite-offset Gaussian fold](https://github.com/eliottcassidy2000/math/blob/3cdbf315c14d90f77992f9bf14bba521cdb3f5a5/research/gilbreath-omission-rate-all-offsets.md) illustrates why dropping the particular offset can hide exactly the first correction. These are curvature identities for the Gaussian atlas, not prime estimates.
