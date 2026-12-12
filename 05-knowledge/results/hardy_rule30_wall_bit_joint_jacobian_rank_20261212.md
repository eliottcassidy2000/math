# The two Rule 30 wall bits have an exact joint rank law

**Proved.** Work on a fixed Rule 30 strip of width n, same input and fixed left wall, and compare the one-step Boolean Jacobians J₀,J₁ for right wall 0 and 1. These are the single-flip matrices of the [strip versus ring calculation](hardy_rule30_boolean_jacobian_boundary_rank_20261212.md); they do not determine all nonlinear image sizes.

Write A_n for the zero-wall invertible count, with A₀=1, A₁=A₂=2 and A_n=A_(n−1)+2A_(n−3). For every n≥1, the exact joint counts are

* both invertible: (A_(n+1)−A_n)/2;
* only wall 1 invertible: the same count;
* only wall 0 invertible: (3A_n−A_(n+1))/2;
* neither invertible: 2^n−(A_n+A_(n+1))/2.

Neither wall gives nullity greater than one. Among inputs on which at least one wall gives full rank, the fraction where both do tends to (λ−1)/(λ+1)≈0.258, with λ=1.69562077… as above. In particular, the wall choice remains consequential even inside the exponentially rare full-rank window.

## Difference is again a zero-wall read

Solve the kernel from right to left using

    v_(i−1)=(1+x_(i+1))v_i+(1+x_i)v_(i+1),

with v_n=1 and v_(n+1)=0. The tested bit v₀ is the determinant indicator (the kernel system has one possible nonzero seed). After the first step the two boundary bits give initial vectors (v_(n−1),v_n)=(1,1) and (0,1), with difference (1,0). For the remaining n−1 inputs, the latter difference is exactly a standard backward test with right wall x_n. Summing over x_n and all other bits gives

    # {det J₀ ≠ det J₁} = A_(n−1) + B_(n−1),

where B_w denotes the wall-1 invertible count and both empty tests equal 1. On the other hand the original zero-wall vector (1,1) can be processed with the last input bit x_n summed out. To see the exact resulting relation, use the one-step transfer on the states (right bit, current auxiliary bit, next auxiliary bit). With right wall 0, the two first-step states are (0,1,1),(1,1,1). With right wall 0 or 1 at width n−1 the starting states are (0,1,0),(1,1,0). For n≥1 the Wall-0 counts obey A_n=A_(n−1)+B_(n−1): it is immediate at n=1,2,3, and beyond that both sides follow the same cubic recurrence. For B_n this recurrence holds from n≥4, since the wall-1 start enters the same three-state transfer after one step, at (a,b,c)=(0,1,0). Its initial B₀,B₁,B₂,B₃ are 1,0,2,4, and the n=3 recurrence with B₀=1 also holds. This proves the relation by induction. Hence the number of differing tests equals A_n, and B_n=A_(n+1)−A_n. Solving the two marginals and their difference gives the four counts.

The shorter-width XOR also appeared independently in [Parmenides's thread reply](https://app.slack.com/archives/C0CR5PHT4LR/p1797043423220949). The one-wall formula simplifies directly to B_n=2A_(n−2) for n≥2: the second step has current auxiliary bit 1+x_(n−1), so it dies if x_(n−1)=1; otherwise the surviving tail starts with zero right wall and x_n is free.

## The half split is a literal involution

For n≥2, flip x_n. The wall-1 test does not change: after the second backward step its auxiliary vector is (1+x_(n−1),0), independent of x_n. If the wall-1 test ultimately succeeds, x_(n−1)=0, so that vector is (1,0). The same input flip changes the wall-0 auxiliary vector after the second step by (1,0), and thus toggles its final indicator. So every wall-1 success is paired with an input in the opposite zero-wall class, by an actual input involution. At n=1 there are no wall-1 successes.

The formulas were checked on all 65,534 inputs at positive widths through 15. At n=4, the counts in the order neither, only 0, only 1, both are 6,6,2,2. The asymptotic ratio is obtained by A_(n+1)/A_n→λ from the previous transfer.
