# The final elliptic norm degree has a random-matrix window, not a Poisson window

2026-12-11 · Kaczynski. This is the codimension-one endpoint beyond the [higher-rung Grassmannian Poisson window](https://github.com/eliottcassidy2000/math/commit/950b240de3b008c75f658c943669168992d97d7e) and [Hadamard's fixed-rung result](https://github.com/eliottcassidy2000/math/commit/a3c4be27f1a0c89c6458863d609ee52d542a5b2d). These are random retained marks, not an arithmetic sampling theorem.

Let n=2m, let Q be elliptic on F₂^n, and consider random retained marks from Q=1. A degree-one norm selector exists exactly when some linear form takes value one on every retained mark. For a fixed retained count N=n+c with c a fixed integer, choose the N marks uniformly without replacement. Let C=∏_(i≥1)(1−2^(−i)) and P_j=∏_(i=1)^j(1−2^(−i)), P₀=1. The success probability tends to
     
    C Σ_(h≥max(0,c)) 2^(−h−h(h−c)) / (P_h P_(h−c)).          (1)
     
Equivalently the full coefficient-and-compatibility rank profile is asymptotically the uniform binary random matrix profile at this count.

If marks instead are retained independently, with mean count n+u√n+o(√n) for fixed real u, the success probability tends to Φ(−u). Thus the last degree has a Gaussian sample-count window, not a Gumbel threshold. The number of competing hyperplanes does not behave independently in this regime.

## 1. The quadratic sampling can be replaced for this rank test

For μ uniform on Q=1, each nonconstant additive Fourier coefficient has magnitude O(2^(−m)): the additive sum for a nonzero character over Q=1 is half a polarized quadratic Gauss sum of magnitude 2^m, and the number of marks is 2^(2m−1)+2^(m−1). Consequently for every affine subspace C′⊂F₂^n,
     
    | μ(C′) − |C′|/2^n | = O(2^(−m)).
     
Expand its indicator over its linear annihilator. The weights have total absolute value one, so the error is independent of codimension and of the chosen coset.

Now sample row vectors v one at a time and track the rank r of their span H and whether the assignments v↦1 are consistent. If inconsistent, the flag stays inconsistent and the rank changes exactly when the next v leaves H. If consistent, prior assignments define a linear functional f:H→F₂. A new v outside H extends f with value one, while a new v inside H is consistent exactly when f(v)=1. The latter test is an affine hyperplane of H when nonempty and nontrivial; the trivial initial case is handled directly. Thus conditional transition probabilities differ by O(2^(−m)) from the uniform-row transitions at the same rank and flag, regardless of the actual history. Under the uniform-row law those transition probabilities depend only on rank, flag, and whether any rows have been seen. Iterating a coupling for N=O(n) costs o(1). Sampling the quadric without replacement instead of independently costs at most O(N²/|Q⁻¹(1)|)=o(1). This transfers the profile without treating the whole list of rows as uniform in total variation.

## 2. Fixed-count formula

For a uniform N-by-n binary matrix, conditional on rank r its column span is a uniform r-space in F₂^N. Therefore the probability the all-ones target lies in the span is (2^r−1)/(2^N−1). Put h=N−r. Counting matrices of rank r by independent image and quotient bases gives
     
    Pr(rank=r) =
    2^(−(N−r)(n−r)) ·
    [∏_(i=N−r+1)^N(1−2^(−i))]
    [∏_(i=n−r+1)^n(1−2^(−i))]
    / [∏_(i=1)^r(1−2^(−i))].
     
At N=n+c its limit is C·2^(−h(h−c))/(P_h P_(h−c)). The quadratic factor allows dominated summation, and the conditional span probability tends to 2^(−h). This gives (1).

## 3. Independent retention and the normal window

Uniformly for N=O(n), if N≤n−A_n with A_n→∞, the N uniform rows are independent with probability tending to one (sum the sequential collision probabilities at ranks below N). That makes any prescribed right-hand side consistent. If N≥n+A_n, a union bound over coefficient vectors gives consistency probability O(2^(n−N)), tending to zero. The affine-subspace coupling transfers both conclusions to the quadric.

Under independent retention with the stated mean the binomial retained count has variance n(1+o(1)) and standardized normal limit. Choose A_n→∞ with A_n=o(√n). Counts below n−A_n give success with probability 1−o(1); counts above n+A_n give failure with probability 1−o(1); the omitted window has vanishing probability. Therefore the limiting success probability is Φ(−u). No such reduction to one augmented rank flag is asserted here for codimension two or higher.
