# A minimizing fixed strip cannot skip rows

**PROVED for fixed-strip projective determinant energy.** In the [fixed-strip reduction and two-row optimum](https://github.com/eliottcassidy2000/math/blob/5f7eb6d033ba46c33fa2747c30c34fec5ff134ce/research/absolute-shtuka-projective-fixed-strip-two-row-optimum.md), choose weights t_h≥0, sum t_h=1, at named heights h=1,...,H. The centered slope intervals have densities φ(h) and half-widths r_h=t_h/(2φ(h)). Write g for the sum of these densities and U(x)=∫g(y) log|x−y|dy. The continuous coefficient to minimize on this simplex is
```
E(t)=2 Σ_h t_h log h + ∬g(x)g(y) log|x−y| dxdy.
```
The row-mass optimum is not yet identified for H≥3. Nevertheless every local minimum has the following exact structural constraints:

1. Its occupied heights form an initial segment 1,...,k. No later row can be used while leaving a lower row empty.
2. In the occupied segment, r₁>r₂>...>r_k, even though the masses themselves have factors φ(h).
3. The two-row minimizer (2/3,1/3,0,...) is a **strict local minimum for every fixed H≥2**. Opening any row h≥3 has first derivative 2 log(h/(2^(2/3)√3))>0.

## Boundary potential proves the row ordering

Differentiating a row mass adds one total unit split equally at its two interval ends, so its first derivative along the simplex, up to an additive constant shared by all heights, is
```
2( log h + U(r_h) ).
```
The same formula applies to an empty row with r_h=0 by continuity, since the derivative of its own self-energy is zero at zero mass (its self-energy is O(t_h²(1+|log t_h|))). The potential is even and strictly increasing on the positive half-line: the integral of log|x−y| over a centered interval [−r,r] has derivative log((x+r)/|x−r|)>0 for x>0 away from r, and extends continuously across r. Positive density mixtures retain strict increase.

At a local minimum all occupied rows share the same marginal cost; empty rows cannot have lower cost. If row j<h is empty and h is occupied, then log j+U(0)<log h+U(r_h), a contradiction. The strict decrease of r_h on the occupied segment is the equality of marginal costs combined with strict increase of log h. Equivalently, at an optimum every occupied h must be strictly below a common threshold exp(L−U(0)), while every missing h in the permitted range is at least that threshold, where L is the common half-marginal cost.

## The two-row solution does not leak infinitesimally into higher strips

At t₁=2/3,t₂=1/3, the active derivative with respect to t₁−t₂ vanishes, and the [known two-row coefficient](https://github.com/eliottcassidy2000/math/blob/5f7eb6d033ba46c33fa2747c30c34fec5ff134ce/research/absolute-shtuka-projective-fixed-strip-two-row-optimum.md) is
```
E₀ = −3/2 + (2/3)log 2 − (1/2)log 3.
```
Put ε on an empty row h and scale the original masses by 1−ε. The old contribution is exactly (1−ε)²(E₀+log(1−ε)) by interval scaling. To first order the new row is a point at slope zero, so the cross contribution is 2ε(log h + Σ t_i log i + U(0)). Here the last two terms sum to −1−log 3 by integrating log|x| on the two centered intervals of lengths 2/3 and 1/3. The new self-term is o(ε). Thus the derivative equals
```
−(2E₀+1) + 2(log h−1−log 3) = 2 log(h/(2^(2/3)√3)).
```
The numerical activation threshold is about 2.749, below row 3. The second derivative along the two-row face is 2 log 8>0 at 2/3, from the centered-interval formula. For any fixed H the other partial derivatives are continuous and strictly separated from the active derivative in a small neighborhood. Moving any higher-row mass back into row 1 therefore lowers energy in that neighborhood; on the remaining face the two-row solution is strictly locally minimal. This rules out a perturbative third-row improvement, not a different minimum at a finite distance or an unrestricted determinant bound.

The same argument for an arbitrary candidate fixed-width optimum improves the search space from an arbitrary row subset to a positive initial block with decreasing slope radii. The conditions are necessary, not a certificate of global optimality. No arithmetic Frobenius or height result follows.
