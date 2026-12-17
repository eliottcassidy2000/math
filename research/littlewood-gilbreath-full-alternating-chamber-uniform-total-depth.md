# A uniform exponential gap cost at any alternating fold

The [exact integer height at the alternating row](https://github.com/eliottcassidy2000/math/blob/b7de331d707bb84efc7dde0d1bffb1a26e230277/research/gilbreath-alternating-krawtchouk-integer-height-and-span.md) gives a bound in the number of folds **after** alternation. Adding the cost of the positive folds **before** alternation gives a bound on the *total* depth, independent of where the alternation occurs.

Take a block of L full prime gaps, all above 2. Require every signed fold before some r in [2,L] to be positive and fold r to alternate strictly. Require all signed comparisons *after* r to be negative, or all to be positive (the direction is fixed throughout). Then one of the **first two or last two** full gaps is at least 2^(L−3) (at least 2^(L−2) in the all-negative case). Thus the chamber has at most log₂ G+3 gaps under a full-gap cap G, *even if r is chosen separately for every window*. Among prime starts in [X,2X], the fraction admitting such a chamber of L gaps is O(log X/2^L), for 2≤L≤X/(10 log X). There is no extra L or r factor in this density estimate.

## Convert both sides of the turn into the same cost

Put k=r−2, let g be the L half-gaps, let u=Δ^k g be the positive row of length L−k, and let h=|Δu| be the length n=L−k−1 row. All earlier forward differences of g through order k are positive. If k≥(L−1)/2, Newton's formula at the last original half-gap gives
```
g_(L−1) ≥ Σ_(j=0)^k binom(L−1,j) ≥ 2^(L−2).
```
This already suffices for either direction, so assume k≤(L−1)/2 below. At k=0, a maximal h at the appropriate end is at least 2^(L−2); the adjacent positive u values then force that size in one of the first two half-gaps for a decreasing chamber or the last two for an increasing one. In the increasing k=0 case the last **or penultimate** gap may be needed; therefore for the unified statement the named slots are **first, second, penultimate, or last**.

For k≥1, repeated summation gives a lower bound on the last half-gap by Σ_i w_i u_i, where w_i=binom(L−2−i,k−1) for 0≤i≤n. These weights decrease.

* Decreasing side: all reverse forward difference rows of h are positive integers, so h_0≥2^(n−1)=2^(L−k−2). At least one of u_0,u_1 is at least h_0. Its summation weight is at least binom(L−3,k−1)≥2^(k−1), the last inequality obtained by choosing one element from each of k−1 disjoint pairs. Thus g_(L−1)≥2^(L−3).
* Increasing side: h_i≥2^i, by positive forward differences. Because u_i+u_(i+1)≥h_i and w_i≥w_(i+1),
```
2 Σ_i w_i u_i ≥ Σ_(i=0)^(n−1) w_(i+1) h_i
               ≥ 2^(L−3) Σ_(j=k−1)^(L−3) binom(j,k−1) 2^(−j).
```
The last sum is twice the probability that a fair Bin(L−2,1/2) random variable is at least k: group by the time of its kth success. Since k≤(L−1)/2 this probability is at least 1/2 by reflection. Hence g_(L−1)≥2^(L−4).

Doubling gives the stated full-gap bounds. For decreasing chambers alone the first, second and last slots suffice. For both directions keep the penultimate slot as well.

For prime starts in [X,2X], the selected slots all lie below 3X in the stated L range, by the prime number theorem. At most O(X/2^L) full gaps there exceed the size threshold, by summing their lengths. Each such gap has at most four preimages among the prime starts, one for each selected slot. Dividing by the number of starts gives the claimed proportion uniformly over r and direction. This combines the exponential cost of the complete sign pattern with the [weaker polynomial bound when only the first decreasing row is prescribed](https://github.com/eliottcassidy2000/math/blob/5f6de60f13926648471aca5bdcb8b08b59f66f86/research/littlewood-gilbreath-alternating-chamber-prime-run-length.md). It does not constrain other sign realizations of the same stencil, or prove the prime-2 wall.
