# Second and third terms of the optimal scalar Artin mesh

The [pinned one-bin derivation](https://github.com/eliottcassidy2000/math/blob/7c194e107d01a5fd98f060cde785fb1ab7dbcc50/research/heraclitus-artin-bin-mesh-factor-and-sharp-envelope.md) gives a positive decreasing smooth scalar envelope f, and cost Σ h_i² f(x_i) on R left-endpoint cells of [0,X]. Equalizing ∫√f gives the best leading term. The next correction is unavoidable, and the third term quantifies exactly how to improve the equal-mass grid.

Let g=√f, J=∫₀ˣg, t=∫₀ˣg (with variable upper endpoint in t), H=t⁻¹, and b=(log H′)′ on [0,J]. Write s=J/R, I=∫₀ᴶ b=log(g(0)/g(X)), and μ=I/J. For positive C⁴ decreasing f on fixed [0,X], X>0, the optimum is
```
J²/R + s² I
 + s³ [ (b(0)−b(J))/6 + (7/12)∫ b² − ∫ (b−μ)² ]
 + O(R^-4).
```
All integrals in the bracket are over [0,J]. In particular the full R⁻² term is (J²/2) log(f(0)/f(X)); it is strictly positive for the Artin envelope. At order R⁻³, the improvement over equal g-mass bins is precisely s³∫(b−μ)². This correction acts on a scalar envelope. It does not authorize changing the arithmetic mesh, where the bin width is used by the same-integer-part condition and the common normalization.

## Derivation and control of the optimum

Let t_i be the left endpoint and s_i=t_(i+1)−t_i the length in mass coordinates; δ_i=s_i−s and V=Σδ_i². Expansion of a single original cost in t gives
```
g(H(t_i))² (H(t_i+s_i)−H(t_i))²
 = s_i² + b(t_i)s_i³ + c(t_i)s_i⁴ + O(s_i⁵)
c = b′/3 + 7b²/12.
```
This follows by squaring the Taylor series of H/H′ in the increment (that is, dividing the increment by H′(t_i)). A minimizer exists on the closed simplex if zero-length cells are admitted. Since f is decreasing, each cost is at least s_i². The equal-mass grid upper bound is Rs²+O(s²), so at any minimizer V=O(s²) and every s_i=O(s). Thus the Taylor estimates apply uniformly to a minimizing sequence.

The cubic sum at this initial precision is s²I + O(s³)+O(s^(3/2)√V): use the left Riemann estimate for Σ b(t_i)s_i and Cauchy–Schwarz on Σ s_i|δ_i|. The quartic sum is O(s³). Comparing against the equal-grid upper bound Rs²+s²I+O(s³) and absorbing the square-root term gives V=O(s³). In particular a minimizer has no zero-length cell for large R, since that would cost at least s² in V.

At this improved precision quadrature yields
```
Σ b(t_i)s_i³ = s² I − (s³/2)∫b′ + 2s² Σ b(t_i)δ_i + O(s⁴);
Σ c(t_i)s_i⁴ = s³ ∫c + O(s⁴).
```
For the first equality expand Σ b s_i³ around s²Σ b s_i. The term 3s Σbδ_i² is O(s⁴). Correcting the left Riemann sum contributes −(1/2)Σ b′ s_i² = −(s/2)∫b′+O(s²). The second equality replaces s_i³ by s³ in Σ c s_i·s_i³, using Σ s_i|δ_i|=O(s²).

Since Σδ_i=0, complete the square in V+2s²Σb(t_i)δ_i using the discrete mean of b(t_i). Its lower bound is −s⁴Σ(b(t_i)−mean)² = −s³∫(b−μ)² + O(s⁴). This uses Σ|δ_i|=O(s) for the unweighted Riemann estimates. For attainment choose
```
s_i = s − s² [b(i s) − average_j b(j s)].
```
These lengths sum to J, are positive for large R, and satisfy t_i=i s+O(s). Therefore each completed-square residue is O(s³), and their summed squares are O(s⁵). The displayed optimum follows on combining the terms and integrating b′. The implied constants depend on f and X, not on the mesh; there is no uniform claim when outer arithmetic parameters vary.
