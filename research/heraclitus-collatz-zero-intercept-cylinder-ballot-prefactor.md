# Collatz forward cylinders: zero intercept and the sharp polynomial prefactor

The [recentered one-step](https://github.com/eliottcassidy2000/math/blob/e08e0099b1e210de5259b86d0000c248f13a722d/research/euclid-collatz-recentered-envelope-exponent-intercept-two.md), [two-shift](https://github.com/eliottcassidy2000/math/blob/c165a196d7546b674b2dde155dc29519f6ae7fe8/research/hadamard-collatz-exact-envelope-intercept-eight-fifths.md) and [eleven-step](https://github.com/eliottcassidy2000/math/blob/6df20eb939fad32ebe76cba8f2b9840f7d265c3e/research/lagrange-collatz-eleven-step-envelope-height-five-fourths.md) arguments control affine envelopes without consulting the least integer in each cylinder. An integer-cylinder assay can use that representative, as in the [depth-26 calculation](https://github.com/eliottcassidy2000/math/blob/3fd1c0bcfde63cc2d278847244e8d307d62c761b/research/heraclitus-collatz-representative-aware-forward-fence.md). Here this distinction yields an all-depth result without an additive height intercept.

Fix λ>0. A residue class modulo 2^t passes if for **every** positive representative y and every admissible positive integer n with 0≤y−n≤K and n>λK, some j∈{1,…,t} gives T^j(y)<n. Here T is the shortcut Collatz map. Write P_t for the fraction of nonpassing residues, α=log(2)/log(3), and ρ=exp(−D(α || 1/2)). Then
```
P_t ≍_λ ρ^t / t^(3/2).
```
There is no +b in the height condition. This proves neither the same result for a continuous two-parameter affine envelope nor eventual descent for every positive integer.

## The affine correction costs only linearly many representatives

Write T^j(y)=A_j y+B_j along a fixed word, with A_j=3^(number of odds)/2^j. Let γ=λ/(1+λ), and choose a fixed q with 0<q<γ. An admissible n satisfies n>γy. If the word first crosses A_j<q before depth t, then
```
 B_j = (A_j/3) Σ_(i<j, step i odd) 1/A_i < t/3,
```
because all pre-crossing A_i are ≥q. Consequently every representative y≥t/[3(γ−q)] descends via this same prefix. At most O_λ(t) depth-t residues have representatives below that line. Thus P_t is bounded above by the fraction with every A_j≥q plus O_λ(t 2^(-t)). Conversely words with every A_j≥1 fail the universal test, by choosing n=y and K=0. These are exact certificates on actual residue classes; each depth-t parity word is one class by the ordinary affine lift.

## Sharp tilted-walk estimate

For any constant c≥0, let the barrier be S_j≥−c, with S_j=#odds through j−αj. The probability under fair bits of staying above this barrier through t is Θ_c(t^(-3/2)ρ^t). For the lower bound it suffices to use c=0 and exactly ceil(αt) odds. Rotate each such word after a minimum of the partial sums read before the end; the nonnegative total makes the wrap legal. Every rotation class has at most t words and supplies a survivor. Stirling's formula gives the claimed lower bound.

For the upper bound tilt the bits to odd probability α. This centers the bounded increments. On paths with endpoint S_t=z, fair probability divided by tilted probability is exactly ρ^t·exp(−θz), θ=log(α/(1−α))>0. We give the ballot prefactor directly.

First, under either the tilted walk or its sign reversal, the chance of remaining above −a for N ticks is at most C(1+a)/√N, uniformly in a≥0. Stop at the first forbidden value. The overshoot is at most one, so the martingale identity bounds E[(S_N+a)·1_survival] by a+1. For a small fixed ε>0, surviving with endpoint distance above the barrier greater than ε√N has probability at most (a+1)/(ε√N). For a surviving endpoint within ε√N of the barrier, condition halfway through. The second-half sum is a translated binomial count (up to sign), whose largest atom is O(N^(-1/2)), so landing in that small interval has conditional probability at most C₀(ε+N^(-1/2)). Choose ε small so the coefficient is at most 1/4 for large N. The recursion on the survival probability at floor(N/2) gives the assertion by induction, enlarging the constant for small N.

Now split the depth t into three contiguous chunks of comparable lengths. If the whole path survives and z∈[r−c,r−c+1) with r a nonnegative integer, the first chunk stays above −c and the reversed-and-negated final chunk stays above −(r+1), since each original suffix point was above −c. These independent events cost O((1+c)(r+2)/t) by the preceding estimate. Conditional on their paths, the middle chunk has to land in a specified unit interval, costing O(t^(-1/2)) by binomial concentration. Multiply by the tilt weight and sum over r; the geometric tail absorbs r+2. The additive O(t 2^(-t)) term from the small representatives is negligible because ρ>1/2. This proves the two-sided law.

The mass estimate concerns the forward-only obstruction under a first-crossing height relation. It neither certifies that every orbit reaches the height relation, nor excludes a stabilized exceptional integer.
