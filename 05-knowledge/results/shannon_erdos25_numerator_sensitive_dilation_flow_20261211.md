# Numerator-aware dilation improves the Erdős #25 grouped bill

Gauss's [grouped denominator certificate](gauss_erdos25_grouped_denominator_fractional_dilation_20261211.md) uses a single weight for every numerator under a given multiplier. We can let the weight depend on which numerator witnessed the hit. For a prime denominator p the resulting optimum is a small weighted allocation problem, with an exact formula for two numerators in a fixed integer ratio.

## Capacity and dual

Let S be a nonempty subset of F_p^× and let d(u,z) be the integer in [1,p−1] congruent to z/u modulo p, for z≠0. Using S or −S merely relabels z. Choose x_(u,z)≥0 with sum over u at most 1 for each z≠0. Define
```
β*(S)=1/p + max_x min_(u∈S) Σ_(z≠0) x_(u,z)/d(u,z).
```
Equivalently, with λ ranging over probability distributions on S,
```
β*(S)=1/p + min_λ Σ_(z≠0) max_(u∈S) λ_u/d(u,z).
```
Indeed the minimum payoff is its least weighted average over λ; finite bilinear minimax interchanges the max and min, and at each z the best response spends its whole capacity on a maximum coefficient. This is optimal for the stated allocation scheme, not an optimality claim for all possible harmonic arguments.

Choose one witnessing u for each active n and map it to y=pn−u. This injects active n into positive integers of residues in −S with y≤pX. Multiply y by d(−u,z) with weight x_(−u,z) for each nonzero z, and also multiply it by p with weight 1. Each product remains in the group's combined centered union M. At a fixed product of residue z≠0 and fixed u, division by the unique multiplier identifies at most one preimage. Thus the total weight there is at most the column capacity 1. At residue 0 there is only the multiplier p, which identifies the preimage directly. The harmonic mass transported is at least β*(S)Σ_y 1/y, hence at least β*(S)/p times the original mass. Every product is at most p²X. The centered harmonic bound gives
```
Σ_(active n≤X) 1/n ≤ [p/β*(S)] H_(p²X) μ(M).
```
The old common-weight packing is a feasible special case and β*≤H_p (every source has at most unit weight per multiplier). Therefore the identical activation-tail argument proves the countable-group density criterion with Σ (p/β*) μ(M)<∞, preserving the same localization to any fixed residue class. For composite denominators one may retain the older grouped certificate; mixed families follow by summing their two valid bills.

## Two numerators: an exact discount

Let S={1,h}, with 2≤h<p and m=floor((p−1)/h). Put H=H_(p−1) and E=H_m/h. For multiples z of h, the two multipliers are z and z/h. For other z the second multiplier has h·d(h,z)=z+jp with j>0. If H≤(h+1)E, then
```
β*({1,h}) = 1/p + hH/(h+1).
```
For the upper bound take λ_1=h/(h+1), λ_h=1/(h+1). The first numerator wins every nonmultiple and ties at every multiple, so the dual objective is hH/(h+1). For a matching primal solution give every nonmultiple wholly to numerator 1. At each multiple give numerator 1 a fraction α=((h+1)E−H)/((h+1)E) and give numerator h the remainder. Their payoffs are H−E+αE and h(1−α)E, both hH/(h+1). This includes h=2 for every odd prime: for m≥1 the difference H_(2m)−(3/2)H_m starts at zero and decreases because its increment is 1/(2m−1)−1/m≤0. For any fixed h the condition holds for all sufficiently large p by H_n=log n+O(1).

At p=7, S={1,2}, β*=373/210, strictly above the common-weight optimum 209/140. For the old optimum one can split the two multiplicative triangle components: the weights for multipliers {1,2,4} have optimum 1, and for {3,5,6} the half-weight triangle has optimum 7/20, with the independent zero target adding 1/7. This strict comparison is exact and does not rely on a floating-point optimization.
