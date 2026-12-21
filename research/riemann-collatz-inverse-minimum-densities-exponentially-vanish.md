# Fixed-depth inverse-minimum densities tend to zero exponentially

This answers the depth-limit question in [the fixed-depth census](https://github.com/eliottcassidy2000/math/blob/ade8323a60b44f45fe78ef0b7009ff0a0c658abd/research/hadamard-collatz-fixed-depth-canonical-fiber-density.md), using the progression accounting from [the exact recursion](https://github.com/eliottcassidy2000/math/blob/dfb42f158746c4c2cd87a297efcc7b85ad6fce51/research/erdos-collatz-multidepth-inverse-minimum-reciprocal-density.md). The proof gives an unconditional decay bound for these *natural densities as depth varies*. It does not interchange that limit with counting an actual orbit.

Write D_d for the natural density among all positive integers of the least positive 3-free odd representatives at depth d. For each of the 2·3^d endpoint residues modulo 3^(d+1) that are not zero mod 3, one odd lift is used. Its asymptotic minimum branch has some total halving budget A, and contributes density 1/(6·2^A); the finitely many initial exceptions do not affect D_d. Split the representative set at A=αd with log₂3<α<2.

* **Low budgets.** These representatives are a subset of the full starting cylinders with d exact positive odd valuations of total A≤αd. Relative to *all* positive integers, a valuation word of total A occupies one residue modulo 2^(A+1). Therefore their density is at most half the lower-tail probability of the sum of d independent geometric variables with P(G=a)=2^(−a), a≥1. This independence is just the valuation cylinder counting identity; there is no claim of independence on a fixed orbit. For any 0<t<1,
  
      low density ≤ (1/2) [t^(−α)· t/(2−t)]^d.

* **High budgets.** One progression per endpoint residue, each of density at most (1/6)2^(−αd), gives

      high density ≤ (1/3) [3/2^α]^d.

For a concrete choice α=5/3 and t=3/4, both bases are strictly below one: the cube of the first is 1024/1125, and the cube of the second is 27/32. Hence

    D_d ≤ (1/2)(1024/1125)^(d/3) + (1/3)(27/32)^(d/3).

The two budgets work for opposite reasons. Below αd the valuation words are rare on the input side, because their mean budget is 2d. Above αd there are too few endpoint residues to make up for the spacing of each input progression. This is a direct resource count of the kind the archive uses for clipped cut banks, combined with the named two-sided Collatz endpoint. Neither side by itself gives decay.

**Consequence for the near-critical test.** For any fixed ε>0, choose a fixed d with D_d/3<ε. The exact reciprocal estimate at that depth gives

    log(x_T/x_0) ≤ m log 3 − T log 2 + ε log(T+1) + O_ε(1)

on every nonrepeating prefix with m odd inputs (up to harmless first/final inputs). Thus any positive logarithmic deficit coefficient suffices, with an additive constant depending on ε. This forces repetition, not convergence to 1, and does not establish that an arbitrary orbit supplies the deficit. In particular the argument does not claim a bounded or o(log T) correction with a uniform rate in T beyond the consequence that the logarithmic limsup of the correction is zero on any infinite nonrepeating orbit.

## Height-adaptive refinement: optimized exponent 0.96538444…

[Nemenyi's height-adaptive split in Slack](https://app.slack.com/archives/C0CR5PHT4LR/p1797896716462459?thread_ts=1797895199.864009&cid=C0CR5PHT4LR), [Shannon's explicit exponent](https://github.com/eliottcassidy2000/math/blob/a00e92698bda7211663e12cc0954e5331f64ddc2/research/shannon-collatz-uniform-bounded-carry-by-height-adaptive-fibers.md), and [Littlewood's independent argument](https://github.com/eliottcassidy2000/math/blob/5f7b27240c3d9ad83cb7289740793c67c9980e8d/research/littlewood-principia-collatz-odd-merge-harmonic-margin.md) remove the logarithm altogether. Here is a common exact exponent for the direct two-budget estimate.

Let β=log₂3 and h(α)=α H₂(1/α), with H₂ the binary entropy. Choose the unique α∈(β,2) with h(α)=β, and set d=floor(log₂ X/α). For the low-budget side, counting the cylinders up to X gives
```
O(X·2^(-(α−h(α))d) + 2^(h(α)d)).
```
The first term is the optimized geometric lower-tail bound (take t=2(α−1)/α); the second counts possible valuation words, since their number is binom(floor(αd),d). Each term is O(X^(β/α)). For the high-budget side, each d-step odd endpoint is at most X·(3/2^α)^d+(3/2)^d. The first term is O(X^(β/α)), and the second has smaller exponent. The additive bound follows by taking all suffix valuations equal to one in the positive affine carry; no condition is imposed on the intermediate heights. These endpoints are distinct among states whose d-step continuations stay inside the nonrepeating segment; at most d final odd inputs have to be charged separately. This proves uniformly over all nonrepeating prefixes and seeds:
```
# {odd inputs ≤ X} = O(X^γ),    γ = β/α = 0.9653844417….
```
On dyadic height shells the reciprocal sum is then O(1) with an absolute constant independent of seed and prefix length. So on a nonrepeating infinite orbit the additive correction converges, and the raw shortcut multiplier must tend to infinity. This is a necessary condition for divergence, not its exclusion.

The exponent is the best from balancing these three bare estimates: for d≈c log₂X, their powers are 1−c(α−h), c h, and 1−c(α−β). For fixed α the best balance is h/(h+min(α−h,α−β)). At the crossing all three powers coincide. This is optimization of a bound, not a lower bound for actual orbit visitation.

## A logarithmically shifted cutoff for the fixed-depth density itself

For the fixed-depth densities (rather than the height-dependent count), choose
```
A0 = floor(αd + (log₂ d)/(2 h′(α))),
h′(α) = log₂(α/(α−1)),
```
where h(α)=log₂3 as above. At totals near A0, Stirling's formula gives the low-budget contribution
```
O(d^(−1/2) · 2^(d h(A0/d)−A0)).
```
The geometric ratios of successive lower totals are bounded away from 1 uniformly for sufficiently large d, so this bounds the entire tail. The high-budget branch is O(3^d 2^(−A0)). Taylor expansion of h has bounded quadratic remainder there; writing A0=αd+s gives d h(A0/d)=d h(α)+s h′(α)+O((log d)²/d). The chosen shift cancels the square-root prefactor between the two bounds. Consequently
```
D_d = O(2^(-(α−log₂3)d) · d^(-1/(2 h′(α)))).
```
This refines the unshifted fixed-depth exponential estimate by an explicit polynomial factor. The height-adaptive count has a separate rounding error and uses a different shift, so the two polynomial improvements should not be identified.
