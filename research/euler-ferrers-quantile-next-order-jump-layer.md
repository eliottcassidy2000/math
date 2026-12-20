# The next transport term resolves the Cantor quantile jumps

Start from the [exact positive-part integral and fractional correction](https://github.com/eliottcassidy2000/math/blob/313d6e256298d3889486fafde0dc340010b461a0/research/gilbreath-ferrers-quantile-threshold-fractal-correction.md). Set a=1/2−ε, s=ε/(2a), and subtract the two known terms from the excess transport cost: let R=D−ε²/(18a)−J(s)/6. Then
```
R = 4 ∫_(0)^(1/3−s/3) [−a y + Q(s+3y)/8]_+ dy.
```
This is the remaining integral beyond the triangular cutoff, with y measured from that cutoff. In particular it is nonnegative.

**Fixed phase.** Fix any v in (1/3,1) and take s=3^(−n)v. By the known confinement estimate the integrand can be positive only for y=O(8^(−n)). Set y=8^(−n)w. The Cantor scaling gives
```
8^n Q(s+3y) = Q(v+3(3/8)^n w).
```
For every w>0 this tends to the right-hand limit Q(v+), including at a ternary jump. Dominated convergence applies on a bounded interval in w. Since a tends to 1/2, integrating the limiting triangle gives
```
lim 8^(2n) R = Q(v+)²/16.
```
This proves the next order 2 log_3(8) is sharp, not merely an upper bound.

**Approaching a jump.** At a ternary jump v let s=3^(−n)[v+λ(3/8)^n] for fixed real λ. Put q_−=Q(v−)/8, q_+=Q(v+)/8 and b=max(0,−λ/3). Then the limiting triangle switches heights at w=b. Integrating each piece gives
```
lim 8^(2n) R
 = 4 [ q_−² − (q_−−b/2)_+² + (q_+−b/2)_+² ].
```
Indeed the side of the jump for each w is determined exactly by the sign of λ+3w. Its sole zero does not affect the integral. For b=0 the coefficient is 4q_+²; for b≥2q_+ it is 4q_−². Thus plugging the fixed-phase coefficient in at a varying phase is not uniformly valid: there is an explicit transition layer. For example at v=2/3, Q(v−)=1/8 and Q(v+)=7/36, so the layer has distinct endpoints 1/1024 and 49/20736. This is a local result for the synthetic Ferrers boundary.
