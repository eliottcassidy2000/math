# Separately marked repunit blocks have a product mixing window

Extend the [fixed number of blocks, one total histogram](https://github.com/eliottcassidy2000/math/blob/0a128cb36805159fecc8c6548298884ab3f83686/research/riemann-hardy-mersenne-sharp-mixing-window-any-fixed-block-count.md) to **R separately prescribed histograms**. Independently choose R uniform L-bit words, with block i having exactly w_i ones, and add them modulo M=2^L−1. This is the residue law of their concatenation. Fix R≥2, suppose each p_i=w_i/L tends to 1/2, and put
```
B = ∏_i (2p_i−1),   H = L B²,
A_R = 2(2/π)^(2R)(1−2^(−2R))ζ(2R).
```
The law mixes in total variation **iff H→0**. If H→h<∞ then its chi-square defect tends to exp(A_R h)−1. If H→∞ then TV→1. A perfectly balanced block is sufficient even when the other blocks have different biases much larger than the common critical bias, as long as every p_i tends to 1/2. Blocks at opposite biases do not cancel each other: the relevant parameter is a product, not the sum.

## Collision calculation with all 2R marks

Use a Bernoulli word with parameter p_i separately for each block, and a second independent copy. Keep all 2R column bit labels as coefficient variables. Allow distinct parameters p_i and p'_i temporarily. On carry states −R+1,…,R−1 the row sum of the collision transfer is
```
(1 + (−1)^s ∏_i(1−2p_i) ∏_i(1−2p'_i))/2.
```
This is the parity test on the difference of the two column totals. The omitted extreme carries require corner pairs with unequal block marks. The Perron law is analytic on a fixed neighborhood of the fair parameters: the fair transfer is primitive, and the support does not change there. Multiplication by its normalized left Perron vector gives the exact same row-sum expression for the Perron value λ, replacing (−1)^s by its mean under that vector. This mean tends to A_R by the fair stationary calculation in the linked proof. Setting p'_i=p_i, we obtain log(2λ)=(A_R+o(1))B².

For each exponential coefficient tilt, the log eigenvalue decomposes into the individual Bernoulli log normalizers plus the log of the eigenvalue at the corresponding tilted Bernoulli probabilities. At the fair vector the latter term has no derivatives of order below 2R by the row-sum expression. Hence the limiting log-Perron Hessian is the 2R-dimensional diagonal (1/4)I. The gradient excess over the independent target means, at the untilted equal pair of bias vectors, is bounded for coordinate i by O_R(B²+|B|·∏_(j≠i)|2p_j−1|). Thus its √L scaling is o(1) for bounded H, since R≥2 and all biases tend to zero. No division by B is used, so this includes any precisely centered block.

The torus saddle is unique: state zero has a zero-label loop and loops with label e_i+e'_j for every i,j; state one has a loop with label e_i for every i. Phase equality in the Perron bound forces all these loop phases to agree, first forcing the common eigenphase to be 1 and then forcing every tilt phase to be 1. Uniform spectral gaps away from that torus point follow by continuity. At the saddle the trace amplitude is 1, and the Gaussian prefactor is (1+o(1))(2/(πL))^R, which matches the product of the 2R individual binomial probabilities of their prescribed counts by Stirling. For explicit uniformity, integrate in radius L^(−2/5), where after Gaussian scaling the gradient displacement vanishes and the third-order remainder is uniformly o(1); uniform quadratic decay handles the surrounding annulus. Consequently 1+χ²=(1+o(1))(2λ)^L for bounded H, which proves the formula and upper mixing window.

## Rotation detects the complement of the window

For A(x)=L⁻¹Σ_j exp(2πi·2^j x/M), each rotation has the same conditional expectation, because rotating bit positions within each block preserves every histogram. Before conditioning, the individual rotation mean is a product over blocks. In each block the largest-phase factor has magnitude at least |2p_i−1|, while the product of the remaining magnitudes has a uniform positive lower bound by the cosine comparison in the [two-block rotation test](https://github.com/eliottcassidy2000/math/blob/12d384c6bebaa796b314dd7f91a2bd40bef2ed37/research/hardy-littlewood-two-block-mersenne-sharp-histogram-window.md). Thus its magnitude is at least c_R|B|. Comparing to the fixed marks costs only O_R(1/L): run the descending-phase sequential mismatch coupling within each block separately and sum the geometrically weighted errors.

Project A onto the direction of the unconditioned mean. Swaps within one block change it by O(1/L), since all rotations' phase fractions at each bit sum to one. Exposing the R fixed-weight blocks gives variance O_R(1/L) by the same within-block swap coupling. Uniform residues also give variance at most 1/L and mean zero by orthogonality. A maximal coupling and Cauchy–Schwarz then give a positive TV lower bound along subsequences with H bounded below, and thresholding halfway between the means gives 1−TV=O_R(1/H) when H→∞. This proves both remaining statements without inferring TV from the second moment alone.

For example, biases p_1−1/2≈L^(−1/8) and p_2−1/2≈−L^(−1/8) make the total count exactly central if chosen symmetrically, yet the separately marked law has TV→1. Thus refining a histogram can invalidate mixing even at exactly the same total weight. This is the complete integer fiber under separate pins, not a theorem about prime-weighted fibers.
