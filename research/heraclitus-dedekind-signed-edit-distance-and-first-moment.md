# Regular-edit distance recovers sign on the Dedekind board

Combine the [single-pair all-Dedekind construction](https://github.com/eliottcassidy2000/math/blob/7a2ad46496622d57f3c2559e2043d46a3751a3f9/research/heraclitus-dedekind-grh-single-pair-tournament-fixed-linear-threshold.md) and [the archived regular-edit metric](https://github.com/eliottcassidy2000/translations/blob/dd04fcfefc8459a012b6bbdf36655f51adc8522f/dirichlet-grh/distance-to-regular-tournament-metagraph.md). Adopt the convention that the score of vertex 0 is m+d and the score of vertex m is m−d. The arrow 0→m is never changed during construction.

Let D(T) be the single-arc reversal distance to any regular tournament on the same vertex set. Then
```
D(T)=0 for d=0;  D(T)=2d−1 for d>0;  D(T)=−2d for d<0.
```
For the lower bound at least |d| net incident flips must improve each marked endpoint, and the only flip that can do both is the direct arc and only if it points from surplus to deficit. For d>0, revert d−1 of the chosen two-path switches and reverse the direct arc; for d<0 revert all |d| switches. These achieve the lower bounds. In particular **the unmarked metric, even without the triangle deficit, recovers the signed integer d**. The cyclic triangle count alone only reads d². No marked path or identity of the regular target is required at readout.

For the **unclipped** boards, all Dedekind GRH is equivalent to the first-moment condition
```
 Σ_(3≤x≤X) D(T_x)/x = O(√X).
```
GRH gives the bound termwise since D≤2√x. Conversely |d|≤D and nonnegativity permits restriction to the recurring arithmetic progression of any fixed field. Interpolating between its samples, using the derivative bound of the original note and the rounding error at most 2, gives `∫_1^X |E_K(t)| dt/t = O_K(√X)`. The interpolation loss is at most O_K(log²(2X)). Summing dyadic shells against t^(−s) shows the Mellin transform of E_K holomorphic for Re s>1/2; its logarithmic-derivative identity then excludes every off-line zero. The graph distance also gives the exact pointwise clipped test `ceil(D(T_X)/2)²≤X` in the finite-size version. Applying the first-moment criterion to clipped boards is vacuous because their distances are unconditionally O(√x).
