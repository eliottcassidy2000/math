# The exceptional lane has a log-log correction

In [the local exceptional-lane branch](https://github.com/eliottcassidy2000/math/blob/78772f00fdaba47b0b48358fd169be968e58513e/research/gilbreath-finite-deficit-exceptional-lane.md), total deficit is 1+ε and the two positive deficits are 1−v and ε+v. Write L=log(1/ε), A=8/3. The unique local maximizing branch near saturation satisfies
```
 v = A ε / [L + log L + log(3/4) − 19/6 + O(log L/L)].
```
In particular the first correction to the leading peeling rule is logarithmic, not a constant times 1/L.

By the two endpoint derivative expansions in the exceptional-lane proof, stationarity gives
```
 v [log(1/v)+log 2−1/2−A] = A ε + O(ε²)
```
on the known branch v asymptotic to A ε/L; the cubic endpoint remainder is smaller than ε². Let H=A ε/v, so H asymptotic to L. Dividing the equation by v gives
```
 H = L+log H + log(2/A)−1/2−A + O(εL).
```
It follows first that H−L=O(log L) and then that log H=log L+O(log L/L). Substitution proves the formula. Keeping the term A v in the small-lane marginal is essential: dropping it changes the constant −19/6. This is a local expansion and does not identify the global optimizer among all interior splits.
