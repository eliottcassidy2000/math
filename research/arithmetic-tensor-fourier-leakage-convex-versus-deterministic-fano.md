# Vector leakage: convexification is exact, deterministic Pareto needs three atoms

Extend [the all-mass one-outlier scalar theorem](https://github.com/eliottcassidy2000/math/blob/982aa4ff7dd88790aaad96ab0bf1cd4edc1aa95c/research/arithmetic-tensor-fourier-leakage-exact-one-outlier-threshold.md) and [Euler's two-orbit tradeoff](https://github.com/eliottcassidy2000/math/blob/5a5453ac73b8fd9a0c248f9d99f37406e81a6b7c/research/arithmetic-tensor-fourier-leakage-seven-clock-orbit-tradeoff.md).

## Nonnegative scalarizations and true vector gap
The earlier proof applies with arbitrary nonnegative weights on good characters. Indeed all its bounds and Gram product comparisons are pointwise or linear sums. Replace every w(d)=Σ_good(1−Reχ(d)) by its weighted version. Hence every nonnegative linear combination of orbit budgets has its minimum at a one-outlier measure. This also proves equality of the upper closed convex hull of all finite leakage vectors and the upper closed convex hull of one-outlier vectors: otherwise separation by a nonnegative functional contradicts the theorem. The convex hull corresponds to randomizing the defect and paying *expected* leakage, not to a single integral lift.

Here is a sharp deterministic counterexample at the smallest Fano clock. Take G=C7 and permutation σ=-1 of the character labels. In each of the three nonzero ±k orbits (k=1,2,3), observe only +k, and omit −k. The trivial orbit can be fully read. Let integral mass m=3. The required orbit leakage at k is L_k(E)=−log|Ê(k)/3|. Compare the three orbit budgets separately.

Take E=δ0+δ4+δ6, the translated Fano difference set. Its autocorrelation is J+2δ0, so every nontrivial normalized Fourier squared modulus is 2/9. Thus the common budget
    B = (1/2) log(9/2)
is attained on all three orbits simultaneously.

No one-outlier measure (2δ0+δd) can meet these same budgets. As multiplication by a nonzero d permutes the three unoriented frequency pairs ±1,±2,±3, one squared modulus equals
    (5+4 cos(6π/7))/9 < 2/9
because cos(π/7)>3/4. That orbit exceeds B. Every such one-outlier has a different failing orbit, not an aggregate failure.

This is the exact minimax optimum for a single split mass-three defect. The only remaining shape is three distinct sites. Parseval gives mean squared modulus over all six nontrivial characters = (7·(1/3)−1)/6=2/9. Hence some of the three observed squared moduli is ≤2/9; equality in the minimax bound forces all six equal and therefore the Fano difference set property. The Fano triple and its translates are precise optimal deterministic witnesses. On the other hand a randomized uniform choice of the three one-outlier directions has equal expected cost in the three orbits and the lower minimax value
    (1/6) log(729/43).
Indeed ∏_{k=1}^3 (5+4 cos(2πk/7))=43, the cyclotomic norm of 2+ζ. The sum of orbit costs cannot beat this uniform mixture's sum by the scalar theorem, and averaging makes the three expectations equal.

Thus the full hierarchy is:
- exact scalar total: one outlier always suffices;
- convexified multiobjective: mixtures of one-outlier defects suffice;
- deterministic individual budgets: a three-atom Fano relation can be indispensable.

This is an exact example where the *same* marked positive integral object matters more than every weighted linear read. It uses tournament-like all-pairs second moments, but the crucial distinction is one global integral lift versus a convex mixture of different lifts. It is directly relevant to the arithmetic comparison budget problem and does not assert any actual shtuka comparison has these budgets.
