# Activating a third strip row has a true energy barrier

For the [saturated-interval strip program](./absolute-shtuka-projective-fixed-strip-two-row-optimum.md), the optimum using the first two integer rows remains a **strict local minimum** on every fixed-width mass simplex. Yet there is a three-row frame with strictly lower energy, using a geometric halving of its slope intervals. Thus adding empty rows by infinitesimal gradient descent from the old optimum cannot find the next phase. This is compatible with [Euler's certified lower bound](./absolute-shtuka-projective-three-row-certified-lower.md): the three-row trial improves on two rows, not on the disk.

## Active rows and their lengths

Let α_j be the row masses and L_j=α_j/φ(j) their saturated centered interval lengths. Put g(t)=Σ_j φ(j)·1_|t|≤L_j/2 and U(x)=∫g(t)log|x−t|dt. Its derivative for x>0 away from endpoints is
```
U'(x)=Σ_(L_j>0) φ(j) log((x+L_j/2)/|x−L_j/2|)>0.
```
Thus U is continuous and strictly increasing on the nonnegative half-line. The mass derivative of the total energy at row j is 2[log j+U(L_j/2)] (also at zero, from the right): differentiating a saturated interval with respect to its mass adds half the change at each endpoint, and the double integral contributes twice. The self-energy α_j² log α_j has vanishing first derivative at zero.

At an optimum the active derivatives are equal. Hence their lengths strictly decrease with the row number. If a lower row were empty below an active higher row, the derivative at its zero mass would be strictly lower, contrary to optimality. Therefore every minimizer at fixed width uses an **initial consecutive set of rows**, and no arbitrary support selection is needed.

## The two-row optimum cannot be left by activation alone

At (α₁,α₂)=(2/3,1/3), both caps are one. The common active half-derivative is
```
λ = U(1/3) = (1/3)log 2 − (1/2)log 3 − 1;
U(0) = −log 3 − (1/3)log 2 − 1.
```
The cheapest unused row is 3, and its half-derivative gap is
```
log 3+U(0)−λ = (1/2)log 3−(2/3)log 2 >0,
```
equivalently 27>16. The two-row restricted second derivative at the optimum is 2 log 8>0. Continuity of the derivatives on each fixed finite simplex therefore proves a strict local minimum there: near the face, remove each positive unused mass by transferring it to row one, which strictly decreases energy by the uniform positive derivative gap in that neighborhood; on the face itself the established minimum is strict. The neighborhood size is not claimed uniform over widths.

## A finite move improves it

Choose masses (1/2,1/4,1/4). Since φ(1),φ(2),φ(3)=(1,1,2), the saturated interval lengths are (1/2,1/4,1/8). Substituting in the exact interval kernel gives
```
E_trial = −3/2 + [−592 log 2+200 log 3+100 log 5]/256
        ≈ −1.61592532.
```
The difference from the exact two-row optimum has sign equal to the sign of −572 log 2+246 log 3+75 log 5. The following integer check proves strict improvement:
```js
if(3n**246n * 5n**75n >= 2n**572n)throw "trial does not improve";
```
Thus the change of active row count can be a discontinuous optimization step, even though the mass problem itself is continuous. This gives a check against optimization by warm-started local descent; it does not determine the three-row optimum or the infimum over widths.

The [exact quotient-chain moments](./absolute-shtuka-affine-repair-entire-quotient-flag-moments.md) distinguish a stage optimum from a compatible route through stages. The [prime bank upgrade penalty](./gilbreath-wrong-sign-upgrade-penalty-actual-primes.md) gives a separate discrete example where preserving an earlier optimum costs something. The [half-disk compactness reduction](./absolute-shtuka-projective-global-compactness-cusp-reduction.md) is the reason the all-width strip infimum matters here, but no arithmetic height consequence follows.
