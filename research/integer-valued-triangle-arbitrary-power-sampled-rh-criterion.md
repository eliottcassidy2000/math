# Any fixed polynomial sampling sparsity still detects RH

[Euler's fourth-power conductor criterion](https://github.com/eliottcassidy2000/absolute-shtuka/blob/ee0664f95f9f8c3b6fff889dd03be3303e6503b1/sources/integer-valued-triangle-fourth-power-sampled-rh-criterion.md) uses one convex interpolation, which by itself stops when the degree gaps exceed the three-quarter exponent. The same test works on **any fixed sublinear-power gap schedule**: every intermediate zero-free strip improves the interpolation of the next step.

Let C_d be the maximal polynomial carry conductor, Γ(x)=log C_floor(x), B(x)=integral_1^x Γ(u)du, and E(x)=x²/2−B(x). Let a_n→∞ be increasing, with gaps O(a_n^α (log a_n)^A) for fixed α<1 and fixed A. Then **RH is equivalent to E(a_n)≥0 for all sufficiently large n**. The same converse holds if the sampled values are allowed a known lower error −O(a_n^(3/2)(log a_n)^M) for any fixed M. In particular, for every fixed positive integer m,

    RH iff sum_{j<p^m} log C_j ≤ p^(2m)/2
           for all sufficiently large primes p.

Replacing primes by every positive integer gives the other power versions. The prime-restricted statement uses the [Baker–Harman–Pintz prime-gap bound](https://doi.org/10.1112/plms/83.3.532): the gaps between consecutive p^m are O((p^m)^(1−0.475/m)). No such result for exponentially spaced samples is asserted.

## Feedback step

Assume a zero-free half-plane Re(s)>β for some β≥1/2. If β=1 use the elementary Chebyshev estimate in the following bound; for β<1 the standard [truncated explicit formula](https://www.sciencedirect.com/science/article/pii/S0022247X23004298), at a half-integer with height comparable to x, implies

    ψ(x)=x+O(x^β(log x)^2).

Each included zero has real part ≤β; the inverse zero-height sum is O((log x)^2) by standard zero counting. The truncated error is O((log x)^2), and moving from a half-integer to x changes ψ by O(log x). The verified conductor layer comparison Γ(x)=ψ(x)+O(√x) therefore gives

    E′(x)=x−Γ(x)=O(x^β(log x)^2)    almost everywhere.

It is enough to know the last sampled left endpoint a_n. The gaps are o(x), so integrate that derivative to get

    E(x) ≥ −O(x^(β+α)(log x)^(A+2)) − O(x^(3/2)(log x)^M).

Let γ=max(1/2, β+α−1). Add a suitably large positive C x^(1+γ)(log x)^J to the eventual tail, where an integer J dominates the stated log exponents. This correction has Mellin integral holomorphic in Re(s)>γ after the normalization x^(−s−2). The [conductor transform](https://github.com/eliottcassidy2000/math/blob/9a0d16bb7c720207c112af688d6e7c4b4e5bafeb/research/integer-valued-triangle-integrated-conductor-rh-criterion.md) is holomorphic at every real s>1/2 and retains every nonreal zeta pole there. If a zero existed to the right of γ, the corrected nonnegative tail would have an abscissa of convergence strictly right of γ and thus a real singularity there by Landau's theorem. The correction is holomorphic there, so this is impossible. Hence the sampled sign forces a better zero-free half-plane Re(s)>γ.

Start with β=1, which needs no new hypothesis. Every feedback step removes 1−α from the exponent until it reaches 1/2. At most ceil(1/[2(1−α)]) steps suffice; using the convex interpolation once at the start can save a step. When α=1−1/m on integer powers this gives a bound of ceil(m/2) steps. The opposite direction follows from the positive margin under RH in the original integrated criterion. Integer sampled degrees give exactly the displayed sum because each conductor jump lands at an integer.

## What the archive analogies actually buy

- [The radial band filter](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/radial-band-filter/README.md) distinguishes shifting a tested band from making a new global assumption. Here each intermediate zero-free region is a proved band that becomes the input to the next interpolation estimate.
- [Sparse exception charging](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/sparse-exception-charging/README.md) prices the missed region before moving the checkpoint. The relevant price is the physical gap times the recovered derivative scale, not gap squared forever.
- [Across-fold seams](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/cross-fold-seams/README.md) keep the same address across layers. The same conductor statistic and degree samples remain fixed in every iteration; only the bound used to cross a gap changes.

The theorem reduces which sampled inequalities would suffice. It does **not** prove any sampled eventual sign unconditionally.

## A conditional barrier for far sparser than polynomial sampling

There is also an exact limitation on a possible false positive for degrees d_n=n^n. If RH is false and the supremum β>1/2 of real parts of zeta zeros is **attained**, E(n^n) is negative infinitely often. Thus an eventual passing sign at n^n would imply either RH or that no rightmost zero exists. This is deliberately weaker than an unconditional RH criterion for that grid.

Indeed the first Riesz mean and the O(x^(3/2)) conductor-delay term give
`E(x)/x^(β+1) = F(log x)+o(1)`, where F(t)=sum_{Re ρ=β} exp(i Im(ρ)t)/[ρ(ρ+1)]. The series is absolutely and uniformly convergent, and zeros strictly left of β contribute o(1) by dominated convergence. There are no real zeros on that line, so no constant mode. For each fixed nonzero frequency u, the averages of exp(iu n log n) tend to zero: the [van der Corput second derivative test](https://terrytao.wordpress.com/2015/02/07/254a-notes-5-bounding-exponential-sums-and-the-zeta-function/) on dyadic intervals uses the curvature u/n and gives O_u(√N) on [N,2N]. The same argument for differences of distinct frequencies makes the sampled mean of F zero and its sampled mean square the strictly positive sum of squared grouped coefficients. A bounded real sequence with those two means cannot have nonnegative liminf: its mean negative part would vanish, the zero mean would force its positive part to vanish too, and then its second moment would vanish. Hence E(n^n) is negative along infinitely many n. The remaining case, a strictly rightward supremum not attained by any zero, is not disposed of by this argument.
