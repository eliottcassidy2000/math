# Sparse controller noise has a compound-Poisson, not Gaussian, limit

[Euler's coupled Gaussian law](https://github.com/eliottcassidy2000/math/blob/1a6401e39c32ba016783c7597477c2fd5af4f1fa/research/euler-mirror-controller-coupled-seam-noise.md) separates ordinary and seam redraws at fixed redraw rates. At the scale where just a finite expected number of marks change, *both* effects have relative size n^(−3/2), and their limit is a sum of two independent compound Poisson laws.

Write F for the [literal mirror-path count](https://github.com/eliottcassidy2000/math/blob/a6859cdb14beda02d493c19b71a0e03c61741597/research/chan-pak-mirror-controller-exact-walsh-spectrum.md) with independent fair marks. Independently redraw each ordinary mark with probability λ/n² and each seam with probability θ/n, for fixed λ,θ≥0. Call the new count F'. Suppose the empirical distribution of normalized controller outdegrees d_i/n converges weakly to μ. Then
```
n^(3/2)(F'−F)/n!    ⇒    Y_edges + Y_seams .
```
The two limits are independent:
- Y_edges has Poisson(λ/4) many jumps, each an independent N(0,16x) conditional on x drawn from the size-biased distribution 2x μ(dx).
- Y_seams has Poisson(θ/2) many jumps, each an independent N(0,4x) conditional on x drawn from μ.

The size-biased law is a probability measure because ∑_i d_i=n(n−1)/2. The characteristic function, permitting variance-zero jumps, is
```
exp{ (λ/4)[ ∫ (e^(−8x t²)−1) 2x μ(dx) ]
    +(θ/2)[ ∫ (e^(−2x t²)−1) μ(dx) ] }.
```
Already when θ=0 and λ>0 there is an atom e^(−λ/4) at zero (and nonzero continuous fluctuations), so extending a Gaussian approximation all the way down to this redraw rate would be wrong.

## Only the quadratic piece survives

For the exact Walsh expansion, the random paired difference has squared norm equal to the sum of squared coefficients times twice one minus the product of retention correlations for those marks. Characters without a seam at level 2k have squared coefficient sum at most (C/n)^k/k! after division by (n!)², by the [uniform Gaussian law](https://github.com/eliottcassidy2000/math/blob/44e715e2492fb9a204ba44401d1c9112660f9207/research/chan-pak-random-mirror-controller-uniform-gaussian-law.md). The corresponding noise factor is O(kλ/n²). Characters with a seam have at most one, because ★ has degree at most one in their selected forest. Choose that owner in n ways and its other controlled mark in at most n ways, and then at most binom(n,k−1)(n²/2)^(k−1) choices for the other owners and their marks. In the same estimate this gives O(C^k/[n^(k+1)(k−1)!]) squared normalized weight. The noise factor there is O(kλ/n²+θ/n). Summing k≥2 for both cases gives O(n^(−4)), negligible after multiplying the difference by n^(3/2).

## Marked jumps

A redraw actually flips an independent fair sign with probability half its rate, independently of its old value. Thus the two flip counts converge to independent Poisson(λ/4) and Poisson(θ/2). Conditional on their counts, the indices are uniform without replacement in the two mark banks. The chance that any two of a bounded number of flips share an owner is O(1/n), since one owner has at most n ordinary marks and one seam. The selected ordinary owner has probability d_i/binom(n,2), while a selected seam owner is uniform. Conditional on the selected labels, all old signs are still independent and fair.

At owner i let S be the sum of its old ordinary signs and m its seam sign. The quadratic numerator is d_i−S²−mS. Flipping one ordinary sign y changes it by 4y(S−y)+2my. Flipping only the seam changes it by 2mS. Multiplying their normalized contributions by n^(3/2) scales these numerators by n^(3/2)/(n(n−1))∼1/√n. The resulting independent Gaussian jumps have the stated conditional variances: sums of independent signs give N(0,x) whenever d_i/n→x (also valid at x=0 by the variance bound), and the extra 2my/√n vanishes. The characteristic functions of those sums converge uniformly over d_i=0,…,n, by the uniform small-angle expansion of cos(t/√n). Combining the independent finite flip lists yields the claimed limit.

This is the sparse-noise law of the marked fold, not a statement about prime path-count coverage.
