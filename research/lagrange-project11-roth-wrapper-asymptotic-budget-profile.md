# The released Roth wrapper has a quadratic asymptotic budget profile

Continue [the exact prime-witness wrapper analysis](https://github.com/eliottcassidy2000/absolute-shtuka/blob/ec103d054c19798992888dcd436499babf0c6699/research/heraclitus-project11-roth-prime-input-and-wrapper-sharp-grid-bounds.md) and [the square-clock envelope](https://github.com/eliottcassidy2000/absolute-shtuka/blob/f0cebe31f79ad8cc421caedd4268d37544e48d10/research/heraclitus-project11-roth-log-budget-sharp-grid-square.md). These identify the sharp finite grid constants and the correct witness input `M=(R+1)D²`. Here we keep the entire legal grid and ask which part survives as the dyadic budget grows. The result is about released formula inputs, not the final height theorem.

Set s=t+1, P=floor(log₂(ds))+2, n=12(floor(log₂d)+1)s²+2, α=log₂(s)/P. Write Q for the concrete wrapper input `(100 M³)^200·3^(100 n²)` in the cited source ledger. Then, **uniformly on the legal grid**,
```
log₂ D/(P²n²) = 3360 α² + O(P^(-1/2)),
log₂ Q/(P²n²) = 4032000 α² + O(P^(-1/2)).
```
In particular the limiting supremum of the normalized wrapper is 4,032,000, attained in the limit with fixed degree and growing accuracy. On fixed accuracy and growing degree it is zero. Every intermediate limit 4,032,000 α² occurs: let d and s grow at prescribed dyadic proportions (or keep one of them fixed at an endpoint). The large finite maximum 1,332,814,322 found in the source pass belongs to a different regime.

## Uniform proof

Put L=log₂ n. The exact n formula gives L=2 log₂ s+O(log P), uniformly since log₂ d≤P. The earlier polynomial cutoff gives log₂ k=O(Pn), hence log₂(2000k⁸+2)=O(Pn). The explicit expansion for log₂ D in the [combined bound](https://github.com/eliottcassidy2000/absolute-shtuka/blob/92f422c2fd6e718c82eb74b309a6c7a336096adb/research/heraclitus-project11-roth-combined-source-input-sharp-modulus.md) shows that every term other than its pure power of two contributes O(1/P) after division by P²n². Its surviving term is
```
210 (floor(L)+2) W² / P²,
W=2 floor(sqrt(floor(log₂(1260n))+1))+3 .
```
Here W²=4L+O(sqrt(L+1)) and L=O(P), so the expression is 840(L/P)²+O(P^(-1/2))=3360α²+O(P^(-1/2)). Finally R=(2000k⁸+2)^(4620n+40) gives log₂(R+1)/(P²n²)=O(1/P). The wrapper normalized log is 600 times the normalized log of M plus O(1/P²), so its leading term is 1200 times that of D.

## The exact scale of the square-clock ripple on the upper grid edge

On d=2, s=2^(P−2)−1, the square-clock envelope gives floor(log₂ n)=2P, W=2 floor(sqrt(2P+11))+3 for P≥5. Put u_P={sqrt(2P+11)}. Direct expansion gives
```
sqrt(P) [log₂ Q/(P²n²) − 4032000]
   = 504000 sqrt(2) (12−8 u_P) + O(P^(-1/2)).
```
Indeed W²=8P+(12−8u_P)sqrt(2P+11)+O(1). All non-clock terms are O(1/P) before multiplication by sqrt(P). The limit set of u_P is [0,1]: between consecutive large integer squares the admissible values of 2P+11 are spaced by two, so their square-root fractional parts have mesh tending to zero and approach both endpoints. Therefore the scaled excess has the full limiting interval [2016000 sqrt(2), 6048000 sqrt(2)], rather than one second-order coefficient. This isolates the genuine square-clock effect from the much larger small-input maximum. The reading edition and all Lean sources are unchanged.
