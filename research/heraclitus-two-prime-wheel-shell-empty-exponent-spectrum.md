# The full empty-window exponent spectrum of a two-prime shell

The [sharp power threshold](https://github.com/eliottcassidy2000/math/blob/19366121558a05b47c3bb5e498c11a552c5c9bdc/research/two-prime-drift-shell-sharp-irrationality-threshold.md) tells when uniform relative shell counts can fail. The [critical-scale three-gap calculation](https://github.com/eliottcassidy2000/math/blob/a0f5fccff36f1dc8c4070c0da309d45478f8285c/research/riemann-gilbreath-two-prime-shell-critical-scale-rotation.md) takes a different microscopic view. The largest actual empty interval has a complete logarithmic exponent spectrum, and **a finite list of allowed sign offsets cannot change it**.

Fix a=log p, b=log r for different primes, and any nonempty finite set of real translates C. Consider the set of log heights
```
   ⋃_(c∈C) { c + ai + bj : i,j≥1 integers }.
```
Let H(T) be the supremum of lengths of open intervals inside [T,T+b] containing no log height from that union. Let Q_j be the convergent denominators of a/b and τ=limsup_j log Q_(j+1)/log Q_j. Then the set of subsequential limits of −log H(T)/log T as T→∞ is exactly
```
     [1/τ, 1],
```
with 1/∞=0. In particular a fixed number of signed choices or fixed residue slices, rescaled to a common step, does not repair the largest holes at the power scale. The statement describes the hole spectrum, not a claim of uniform relative counting at either threshold endpoint.

## Proof

For each c the eligible i form a consecutive prefix of length T/a+O(1), with only O(1) boundary rows. In the block [T,T+b], each eligible i contributes the point with circular coordinate (c+ai)/b mod 1, except possibly the boundary rows where the lower limit j≥1 matters. For one translate, the first Q_j eligible points form a complete rotation block whenever Q_j≤T/a−C_0 for a fixed C_0. Match those Q_j points to the permuted mesh of the convergent: the circular distance is at most 1/Q_(j+1)≤1/Q_j. Thus H(T)≪b/Q_j for the largest such denominator. For all T, there are O(T) total points in the block; partition by them and its endpoints to get H(T)≫1/T. These bounds show liminf at least 1/τ and limsup at most 1. Taking T=a(Q_j+C_0) shows exponent 1 is attained.

For the opposite direction, let m=|C| and choose n in a range Q_j+C_0≤n≤Q_(j+1)/(16m), whenever the ratio is large enough. Take T=an. All eligible rows, including the O(1) boundary rows, have i≤n+C_1. Hence every log-height point in [T,T+b] lies within normalized distance at most (n+C_1)/(Q_j Q_(j+1))≤1/(8mQ_j) of one of m translated Q_j-point meshes, for large j. The union of these at most mQ_j neighborhoods covers at most a quarter of the circle. Its complement has at most mQ_j components, so it has a gap ≫1/Q_j. Cutting the circle at the endpoint of the log block loses at most a factor two. The upper mesh bound also applies, giving H(an)≍1/Q_j throughout this band. If τ>1, choose a subsequence approaching the growth exponent τ and take n=floor(Q_(j+1)/(16m)); this realizes 1/τ, also when τ=∞. For any interior exponent β with 1/τ<β<1, choose infinitely many j for which Q_(j+1)≫Q_j^(1/β) with a power to spare, and take n=floor(Q_j^(1/β)). This realizes β. If τ=1 the two general bounds already force convergence to 1.

The lower bound works for any positions of the translates; it does not rely on them being distinct modulo b or avoiding cancellation. In particular the exponent statement is compatible with the [exact 30/90 signed pairing](https://github.com/eliottcassidy2000/math/blob/ad328118dda59fc49a421e5b1fcc2749548f3c46/research/gilbreath-primorial-sign-drift-pairing-exact-facet.md); the relevant shell model here has two free exponents with any others fixed. It does not infer a hole spectrum for three or more independent exponent directions.

Numerical illustration only: for p=2,r=3 and translates log 30, log 77, log 90, direct enumeration of the block starting at a Q_j gives Q_j H(aQ_j)/b approximately 0.802, 1.036, 1.221, 1.023, 0.983, 0.919 at Q_j=65,84,485,1054,24727,50508. Finite examples do not decide the irrationality exponent of a log-prime ratio. These are holes among wheel-phase heights, not among actual primes.