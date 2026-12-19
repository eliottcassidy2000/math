# A complement-denominator lower bound for every nonterminal positive Collatz cycle

Continue the [TT-rigidity transfer and exact localization criterion](https://github.com/eliottcassidy2000/math/blob/753718bb363668fe18055ec2bc2b1007d936d7ce/research/heraclitus-tt-rigidity-collatz-complement-localization-criterion.md). Use the [Monks–Yazinski parity-complement autoconjugacy](https://monks.scranton.edu/files/pubs/AutoConjV13.pdf). It preserves each truth-table degree. The following bound only uses the arithmetic mark before quotienting.

**Theorem.** If a positive integer belongs to a nonterminal Collatz cycle of least shortcut period m and a parity-complement point has reduced denominator d, then **m<2d**. In fact
    m ≤ d · log(27/2) / [6(log(100/81) + (log 2/log(16/5)) log(81/80))],
whose constant is below 1.989. This restricts a possible cycle; it does not assert one exists or address escaping trajectories.

## Preserve the denominator and count distinct large-product factors
The complement cycle has the same period: Ω is invertible and commutes with T. Its periodic bit word gives a rational point with reduced denominator dividing 2^m−3^j, where j is its count of odd steps, hence coprime to 3. The denominator d stays fixed throughout the cycle, by the numerator formulas for the two branches. The complement point cannot pass through zero (the corresponding integer would be −1). Its real sign cannot cross from positive to negative, so it is either positive throughout or negative throughout. A negative complement cycle is impossible: the positive orbit avoids 1 and 3 (both reach the terminal cycle), so at each integer odd step the absolute product of the two *numerators* changes by at most (3+1/5)/4=4/5. At a negative rational odd step which remains negative, the product changes by strictly less than 3/4. The even member supplies the other halving. A whole period would therefore shrink the product.

Write k for the original cycle's odd count. At integer odd steps the product of the two positive numerators changes by at most 4/5. At a complement odd step with numerator A it changes by (3+d/A)/4. Set λ=81/100 and
    F(x)=max(0, log((3+1/x)/(4λ))).
The log-change over one period is bounded above by
    m log λ − k log(81/80) + Σ F(A/d),
where the sum is over the complement odd steps. Each A is a distinct positive odd integer, because the denominator is fixed and the cycle has least period m. The function F is nonnegative, convex (the second derivative before truncation is 1/x²−9/(3x+1)²>0), and vanishes for x≥25/6. Midpoints on intervals of length 2/d therefore give
    Σ F(A/d) ≤ Σ_(j≥1) F((2j−1)/d) ≤ (d/2) ∫₀^∞ F(x) dx = (d/6)log(27/2).
The integral follows by integrating log(3x+1)−log x−log(4λ) on [0,25/6]. Finally, applying the branch multipliers to the original cycle alone gives 2^m≤(16/5)^k because every odd integer in it is ≥5. The log-change of the paired product over a period is zero. Substituting k≥m log 2/log(16/5) gives the claimed bound.

The distinct-numerator condition is crucial. Replacing it by a finite residue label would allow the same exceptional small factor to be charged repeatedly and lose the bound, which is why this transfer is not an ordinary truth-table-degree argument. This is a height constraint on rational complements of hypothetical periodic integer trajectories, not an automorphism-tower equivalence.
