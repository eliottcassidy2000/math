# A logarithmic dip is necessary in the sharp one-fifth Mondrian law

Let d_N be the least 2-adic valuation of a clearing side of a perfect N-tile square in the two-24-panel full-cut grammar. The [one-late-prime theorem](https://github.com/eliottcassidy2000/math/blob/97339aaabf67098f20921d6e4f81e692747d1a52/research/mondrian-two-panel-one-fifth-logarithmic-error-one-late-prime.md) proves d_N=N/5+O(log N). This cannot be strengthened to N/5+o(log N), let alone N/5+O(1).

Set k=2^j with j≥6, a=2^k−2, and take
```
N = 5a/2 − k/2 − 11 = 5·2^(k−1) − k/2 − 16.
```
Use the same construction: inner sizes a,a+1 and outer start m=2a+1. Its validity proof does not require a to be within one of 2N/5: the real width checks only exclude a∈{24,32,44,384}; the late prime can be selected in (m,6m/5) because N/2<m and 6m/5<N for these parameters. It then screens rotated collisions exactly as before. Thus these are certified actual tilings.

The integer formulas give a short replay. Write F=N/2. Then v₂(N)=4, s₂(a)=k−1, and
```
F = 2^k + (2^(k−2) − (2^(j−2)+8)).
```
Taking the binary complement of 2^(j−2)+7 in k−2 places gives s₂(F)=k−5. The two terms in the valuation formula now tie *exactly*:
```
T = a−k−18,
S = N−2a+4 = (a−k)/2−7,
T−S+v₂(N) = S.
```
The maximum width valuation is T−S>0 and the minimum is −S, so the constructed clearing side has valuation S, with
```
5S − N = −2k−24.
```
Hence d_N ≤ N/5 − (2/5)log₂N + O(1) on this infinite sequence. This exhibits a real logarithmic saving, not just slack in the digit-sum estimates. It does not say that the exhibited construction is optimal at these N.

Example: k=64 gives N=46,116,860,184,273,878,992 and S=9,223,372,036,854,775,768; then 5S=N−152. The finite width checks use the original 24-panel, not an enumeration of this many tiles.

An archive connection is [guarded Fibonacci placement](https://github.com/eliottcassidy2000/math/commit/e902889af448c3e84dd6b3887a47cc4b0d78702b): here the long run of ones plays the complementary role to a guarded address. Instead of storing an arbitrary choice, a terminal subtraction leaves almost all population counts intact while making the two denominator budgets agree. There is no claimed equivalence to Zeckendorf coding.
