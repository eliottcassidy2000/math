# The Rule 30 collision distance spectrum: macroscopic on rings, bounded on strips

**Proved.** Sample a uniformly random *ordered pair of distinct inputs with the same one-step output*, at a fixed width n. On a periodic ring, every such pair differs in at least ceil(2n/3) positions, and its typical distance is 0.77465118… n with asymptotically Gaussian fluctuations. On fixed-wall strips, collision distance instead has a limiting distribution of bounded mean: 6 at right wall 0, 4 at right wall 1. This refines [Weil's total collision count and cyclic mask condition](https://github.com/eliottcassidy2000/math/commit/d7f8c2e53678bbdf1be0ca13aa5018b604c65af4). These are actual pairs, not the single-input zero counts in the Jacobian rank law.

## Ring: exact spectrum and limit law

For n≥3 there are two ordered collisions at distance n (the constant inputs). For 1≤r≤floor(n/3), the exact number at distance n−r is

    (n/r) binom(n−2r−1,r−1) · 2^r.

No other distances occur, so ceil(2n/3) is attained. Indeed, a mixed collision mask has r isolated zeros, with at least two ones between neighboring zeros. Cyclic compositions of the n−r ones into r runs of length at least two give the binomial coefficient, with n/r accounting for the available marked starts. Every run has two independent assignments to the colliding base input by Weil's mask rule.

Mark a zero of the difference mask by t. The enumerator on labeled rings is tr(H(t)^n)+1 with
```
H(t) = [[0,0,2t],[1,0,0],[0,1,1]].
```
As in Weil's count, the weighted cyclic tiling uses 1 and 011, the latter tile now carrying weight 2t. The all-one mask has weight 1 in the trace and weight 2 in the collision count. The Perron root λ(t) solves λ³−λ²−2t=0. It is analytic near t=1, with a spectral gap. The normalized moment generating function of the zero count is therefore asymptotic, uniformly in a complex neighborhood of zero, to (λ(exp(s))/λ(1))^n. Taylor expand at s=0 and substitute s=iθ/√n to get the central limit theorem. With λ=λ(1)=1.69562077… the mean and variance slopes of the **distance** are

    mean/n → 1−(λ−1)/(3λ−2) = 0.77465118…,
    variance/n → λ(λ−1)/(3λ−2)^3 = 0.04010047….

## Strip: exact generating functions and limiting distances

The difference mask d is zero off the strip. The collision equation at row i for base input x is
```
d_(i−1)+d_i+d_(i+1)+x_i d_(i+1)+x_(i+1)d_i+d_i d_(i+1)=0
```
over F₂. The exterior x bits are fixed. A nonzero mask must terminate in a 1, otherwise the last pair of zeros propagates back to the whole mask. It consists of g≥0 leading zeros, then runs of ones separated by single zeros. Each nonterminal run has length at least two: an interior zero forces x=0 there, and the row just to its left forces a preceding pair of ones. The terminal run has length ≥2 at right wall 0 and length 1 at right wall 1, by the last row d_(n−1)+1+x_(n+1)=0.

The last leading zero, if any, forces x=1, and the other g−1 leading zeros are free. Each run of ones has one free base bit because its successive XORs are prescribed, and all the interior zero bits are fixed. Thus a mask with j+1 runs has exactly 2^(j+1+max(g−1,0)) ordered collisions. Neither the test nor the count depends on the fixed left wall.

Let z mark width and y mark distance. Leading zeros contribute G(z)=(1−z)/(1−2z). A nonterminal run with its zero separator contributes 2z³y²/(1−zy). The exact nontrivial ordered-pair enumerators for the two right walls are consequently

    C₀(z,y)=G(z) · 2z²y²/(1−zy−2z³y²),
    C₁(z,y)=G(z) · 2zy(1−zy)/(1−zy−2z³y²).

For y near 1 the simple pole at z=1/2 dominates uniformly. After normalization by the total pair count the limiting probability generating functions are

    wall 0: y²/(4−2y−y²),
    wall 1: (2y−y²)/(4−2y−y²).

Both evaluate to 1 at y=1 and their derivatives give means 6 and 4. The width tail estimate in this bounded neighborhood also justifies moment convergence.

## Replay boundary

A direct grouping by literal Rule 30 output checked all 49,140 input states across the two wall settings and ring through width 13, testing the predicted multiplicity at every nonzero mask (49,103 mask checks and 31,652 actual ordered collision pairs). The change from bounded to macroscopic distance is for this specific one-step finite comparison, not the infinite single-seed trajectory.
