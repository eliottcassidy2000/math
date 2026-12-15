# A necessary square-root budget for a phase-uniform wheel reset

The [phase-uniform constructive reset](https://github.com/eliottcassidy2000/math/blob/a7add9a37113ecb9532a5d1d1fa8105968a358ef/research/gilbreath-wheel-square-root-phase-independent-reset.md) has optimal order in D. The second endpoint adds an exact extra constraint beyond the elementary first-coordinate bound.

**Theorem.** If L consecutive steps reset every endpoint of the odd D≥3 wheel at every entrance phase, then
```
floor(L²/4) ≥ D−1+ceil(sqrt(D−1)).
```
In particular no phase-uniform sub-square-root reset exists, even if composite intermediate labels are unlimited. The argument uses the joint endpoint constraints; counting only first coordinates gives merely floor(L²/4)≥D−1.

**Proof.** Use the same endpoint change coordinates, namely (Σt, Σt²) for the subset of plus steps. Take the entrance phase for which t are the L consecutive integers closest to zero: for L=2m use −m+1,…,m, and for L=2m+1 use −m,…,m. Take all negative positions as the base subset. Toggling any position increases the first sum by |t|, and changes the second sum by either +t² or −t². Thus the first increment belongs to [0,W] for W=Σ|t|=floor(L²/4). If W<D−1, some residues are missing. If W≥2D−2, the displayed necessary bound already holds. Otherwise put h=W−D+1. Then 0≤h≤D−2, and the requested first increment h modulo D has exactly one representative in [0,W]: h itself, since h+D=W+1.

Every way of realizing that first increment has total toggle weight h. Its second increment has absolute value at most Σ|t|²≤h² and has parity h. Therefore there are at most h²+1 possible second increments, before reduction modulo D. Surjectivity at this first residue requires h²+1≥D, proving the result.

This use of centering does not require the wheel to be prime. The phase normalization still uses that D is odd to pass from the physical signed endpoint change to the subset-sum coordinates. The obstruction is independent of whether the tent is later joined to a reverse packet. It is not a lower bound on the optimal number of composite labels along paths that can reset.

A slightly sharper finite necessary test uses the support of the bivariate product over these centered positions: each positive t contributes (1+u^t v^(t²)), each negative −t contributes (1+u^t v^(−t²)), and zero is irrelevant. For every residue a, the coefficient support in v of the u-degrees congruent to a must cover all D residues. Using the extreme unique representative h makes a single coefficient sufficient to disprove an attempted budget. Tracking both coordinates is essential, just as pairing lower and upper bins in the [block-parity reflection](https://github.com/eliottcassidy2000/math/blob/337e1a17df42b1de693f121df5ccd4b9eed87725/research/scalar-block-parity-spill-exponential-root-filter.md) avoids a lossy one-coordinate estimate.
