# Typical Rule 150 activity grows strictly slower than its Fibonacci mean

For the elementary public singleton, let N_k be the integer with the first k digits of an infinite fair binary word (including leading zeroes), and let M(N_k) count the [nonconstant lanes of the fixed column](https://github.com/eliottcassidy2000/abstract-structures/blob/d72bbc463b3b95539398fc6825126d8f86154161/abstract-concepts/rule150-fixed-column-activity-fibonacci-covariance.md). There is a deterministic γ with

    (1/k) log M(N_k) → γ   almost surely,
    0 < γ < log φ,       φ=(1+√5)/2.

The finite prefixes N_k have the uniform dyadic distance law. The [mean grows with rate log φ](https://github.com/eliottcassidy2000/math/blob/b6a549aab042ff5d9435c7f3fda218d96925df6d/research/rule150-fibonacci-active-lane-exact-dyadic-sum.md); the [second moment](https://github.com/eliottcassidy2000/math/blob/629536677a0b29a4f180b5ced6c8f0af0ce0e4c9/research/cauchy-rule150-active-lanes-second-moment-cubic.md) alone does not prove a distinct typical rate. A strict three-digit Jensen gap does.

## Matrix product and strict inequality

Use the adjacent triple v=(a,b,j) and append one bit via T₀v=(2a,j,a+b), T₁v=(j,2b,a+b). The initial v=(0,1,1) gives a=M(N_k) after k digits. For ℓ(v)=a+b+j/φ we have E[ℓ(T_b v)]=φℓ(v) and ℓ(T₀v)−ℓ(T₁v)=2(a−b). Thus W_k=φ^(−k)ℓ(v_k) is a nonnegative martingale.

On the compact slice of nonnegative v with ℓ(v)=1, consider the expectation of sqrt(ℓ(T_{b3} T_{b2} T_{b1}v)/φ³). It is at most one, with equality only if every terminal ℓ value is identical. This would force equality of the two children at every preceding node as well (their remaining-step conditional means are scaled by the same power of φ). First it forces a=b. At the first zero child it forces j=2a, so that child is (2a,2a,2a). At its zero child the first two coordinates are 4a and 2a, unequal. Since ℓ(v)=1, the earlier a is positive, a contradiction. Continuity and compactness make the maximum κ strictly less than one. Iterating in three-digit blocks gives E sqrt(W_k)≤C κ^floor(k/3). For some δ>0, Markov's inequality and Borel–Cantelli imply limsup k^−1 log ℓ(v_k)≤log φ−δ. They also give exponential decay in k of the probability that M(N_k) exceeds exp(k(log φ−δ)) if δ is taken small enough.

## Existence and positivity for the actual count

Products of the two nonnegative matrices have infinity norm at least one and at most 2^k. Apply [Kingman's subadditive ergodic theorem](https://academic.oup.com/jrsssb/article/30/3/499/7026968) to the iid matrix shift: the norm has a deterministic logarithmic growth rate γ. That is also the rate of the total vector size. Indeed the starting vector becomes strictly positive at the first digit 1, which occurs almost surely at finite time; applying a nonnegative matrix to a fixed positive vector bounds its output norm above and below by constant multiples of the matrix norm. A finite initial prefix does not change the rate of the tail product (take the simultaneous full-measure set of all starting times).

The fixed word 01001 has product with rows (4,2,1), (2,2,4), (5,5,2). It maps every nonzero nonnegative vector to one whose minimum is at least its previous maximum. Between these words the minimum cannot decrease, and the maximum grows by at most a factor two per digit. On disjoint five-bit blocks the word occurs with frequency 1/32 and the gaps are almost surely O(log k), by the geometric tail and Borel–Cantelli. Thus the first coordinate stays within a subexponential factor of the full vector at every large k. Moreover each hit multiplies the minimum by at least seven, so γ≥log(7)/160>0. The Jensen bound above gives the strict upper separation.

This establishes a typical-vs-mean gap for a public additive control. It does not estimate a nonlinear Rule 30 column, nor does it identify the numerical value of γ.
