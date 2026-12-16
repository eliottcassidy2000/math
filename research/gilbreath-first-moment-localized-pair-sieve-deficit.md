# First-moment saturation would use the full two-prime sieve allowance

Work on the mod-8 phase and assume RH as in the [first-moment reduction](https://github.com/eliottcassidy2000/math/blob/96dbe2ec84bace832e2155c6f14514b3ea0c7ef9/research/gilbreath-affine-phase-first-moment-short-band-tail.md). The [plateau criterion](https://github.com/eliottcassidy2000/math/blob/78e4a1276c9d02a6748c7ee86778dfb4816d4ecd/research/gilbreath-phase-rigidity-forces-prime-count-plateaux.md) is a test on counts within individual starting windows. A different test averages **prime pairs at specified offsets**, with a positive-deficit rule that cannot be cancelled by a different part of the band.

Let `p_st = Pr(L+s and L+t are prime)` for distinct even offsets in the medium band. Normalize the positive coefficient weights a_s to total one, calling them w_s. Write `Γ(d)` for the factor in the weighted sieve, and choose a uniform deterministic `ε_X→0` in
```
ℓ² p_st <= (16+ε_X) Γ(s−t).
```
For any subset J_X of ordered distinct offset pairs define the nonnegative weighted deficit
```
D_X(J_X)=sum_((s,t) in J_X) w_s w_t [(16+ε_X) Γ(s−t)−ℓ² p_st].
```
Writing M_X for the first absolute moment scaled by log ℓ/ℓ, one has
```
12−M_X >= D_X(J_X)/4 + o(1)
```
uniformly in J_X. To see it, the medium read is `B=(ℓ/2)(1+o(1)) sum_s w_s 1_(L+s prime)`. Its diagonal second-moment contribution is o(1), since the maximum w_s is O(1/(ℓ log ℓ)) and the marginal is O(1/ℓ). The weighted Γ-average off the diagonal is 1+o(1). Thus `4−E B² = D_X(all)/4+o(1)`, and the [exact endpoint identity](https://github.com/eliottcassidy2000/math/blob/207743046984f6bf79d15ea55189ac1068c0dc10/research/gilbreath-first-moment-upper-endpoint-rigidity.md) reads `12−M_X=4−E B²+E g(B)+o(1)` with g nonnegative. This proves the claimed local deficit bound.

For example, take the cross pairs between the two halves split at ℓ^(3/2), in both directions. Their weighted Γ-mass tends to 1/2 by the same divisor expansion in the source (for fixed divisor, the two separate normalized harmonic bands are each equidistributed). If an upper bound for those cross pairs replaces 16 by `16−δ` after weighting, then the endpoint drops to at most `12−δ/8`. No matching improvement is needed for same-band pairs. More generally one may use any finite family of disjoint tests and add their deficits. At saturation the weighted pair measure must converge in total variation to the entire sieve allowance; it is not enough to have its total weight look large on a few offsets.

This isolates what a prime-pair estimate has to save, without asking for a full pair asymptotic or full short-interval concentration. It supplies no unconditional savings for such a positive-mass family by itself.
