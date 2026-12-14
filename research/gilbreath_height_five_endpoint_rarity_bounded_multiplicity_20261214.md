# Rare height-five origins transfer to rare wall endpoints without a wide-band penalty

Two existing results count different carriers. [Gauss's endpoint signatures](https://github.com/eliottcassidy2000/math/blob/5223c6f9c06f16e3eb09113e838669bb2f3c345c/research/gilbreath_height_five_endpoint_signatures_sparse_20261214.md) use the last black depth and the mod-three endpoints of the required row-two strip. [Hadamard's whole-bill sieve](https://github.com/eliottcassidy2000/math/blob/1aa1cf3baa0f7b34641500104d3e4b48deb97f5b/research/gilbreath_rare_affordable_origin_quadratic_loglog_20261214.md) bounds the frequency of cheap starting gaps. Taking a union over all possible endpoints within the sublinear width would lose the sieve saving. The rightmost-strip placement and separation give a bounded multiplicity instead.

## Statement

Index the half-gaps by j, starting with g₀=(5−3)/2. A wall at depth N ends at prime p_(N+1). Let s(N)<N be its last odd wall bit. Define an **augmented height-five signature** by these finite tests:

1. N is even in the wall **color**, not necessarily as an index. Its last black depth s satisfies the known height-five timing window, in particular s=O_θ(N^θ) for a fixed 7/12<θ<1.
2. Row two is divisible by 3 on [N−s,N−2], but its predecessor at N−s−1 is not divisible by 3, when it exists.
3. In the raw gap interval [N−s,N] there exists a height-five gap having some path whose total cost over its first d=⌊log₂(log X/3)⌋ steps is at most 3, where X≤p_(N+1)≤2X.

Condition 3 is only an early test on a seed in the correct interval: it does not require that its path actually continues to the wall. In particular we are not counting actual first failures of a single infinite tape (there could trivially be at most one). A first orange wall cell of height two with height-five origin must pass all three tests, by the [rightmost mod-three strip](https://github.com/eliottcassidy2000/math/blob/e66742deb5df4c5bc4284faa04eada42e350e3d8/research/gilbreath_first_even_failure_forces_rightmost_mod_three_strip_20261214.md) and [the predecessor check](https://github.com/eliottcassidy2000/math/blob/b8f0e94662422db52fbdcbabd6841bf31f95bb7d/research/hardy_gilbreath_height_five_white_run_endpoint_20261214.md).

**The number of augmented signatures with p_(N+1)∈[X,2X] is at most**
```
(X/log X) · exp(−(1/(2 log 2)+o(1)) (log log X)^2).
```
This transfers the *same* logarithmic saving from sources to possible endpoints. It does not eliminate the remaining exceptional cases.

## Bounded-fiber transfer

For a sufficiently large dyadic index band [Y,2Y), all signatures have the same s: the timing upper bound forces s<Y, so it is the last black bit before Y. Distinct signatures in the band differ by at least s. Indeed for N<N′, the predecessor N′−s−1 of the new divisible strip cannot lie in [N−s,N−2]. It is larger than N−s, so it must be >N−2, giving N′−N≥s. This is the same separation as the older endpoint count.

Now **retain the named origin** j. Its possible endpoints in this dyadic band are in [j,j+s]. With spacing at least s, there are at most two, even if both boundary cases are allowed. This count does not assume that different signatures have distinct origins. There are at most three relevant dyadic index bands for endpoints with prime value in [X,2X], by the prime number theorem N∼p_(N+1)/log p_(N+1). Hence a given seed is charged at most six times. Also j≥N−s=N−o(N), so its starting prime lies in [X/2,3X] for large X. Indeed π(X)−π(X/2) is a positive fraction of π(X), while the index displacement is o(π(X)).

Apply the fixed-height case of the whole-bill sieve in this fixed-factor physical range. One can keep d=⌊log₂(log X/3)⌋ throughout: changing X to a constant multiple inside the sieve changes ℓ=log log X by o(1), and its shape bound for the restricted seed 5, fixed budget 3 and this integer depth is
```
(X/log X) · exp(−dℓ + (log 2)d²/2 + O(d log(d+2)+ℓ)).
```
As d=ℓ/log 2+O(1), the stated exponent follows. Multiplying by the bounded number of aliases changes no leading coefficient.

**Transfer principle.** If an endpoint test supplies windows of width W into the seed space and candidate endpoints are spaced at least W on each region where that width is fixed, the seed sieve lifts with multiplicity at most two per region. For height five the clock s and the right edge jointly give that condition. Dropping the right-edge mark, or forgetting the nonmultiple immediately before the strip, destroys this saving. Nothing here yields the corresponding strip and spacing for unbounded starting heights.
