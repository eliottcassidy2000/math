# One marked Gilbreath shell error can amplify quadratically

Extend [Erdős's two-shell stability bound](https://github.com/eliottcassidy2000/math/blob/9477dac058c44731b81973ac28a14c31f4357cdf/research/erdos-gilbreath-two-shell-pascal-overlap-stability.md) by fixing the **one** nonextreme seed and retaining its address. An outermost marked error keeps its magnitude; one place in it can grow linearly; two places in it can grow quadratically. No second nonextreme seed is required.

Index the raw inputs 0,…,n from the left endpoint. Start from the extremes 0,C except for one seed k at distance ε from its marked extreme. Write b_r(i) for the XOR label, and e_r(i) for the error magnitude divided by ε. When the two physical shells are separated, a child with label 1 adds the two parent errors and a child with label 0 takes their absolute difference. Always in this regime,
```
e_r(i) <= binom(r,k−i),
```
with out-of-range binomials zero. This follows by comparison with addition at each step and retains the mark rather than charging all seeds. For k=0,1,2, taking C>2ε max(n²,1) suffices to keep the two shells separated through depth n: induction uses the same binomial bound at a mixed child to certify the correct order of its parents. The purely formal error recurrence can also be replayed without picking C.

For k=0 there is only one possible path; the apex error is 1. For k=1 the upper bound is n, and it is attained by the raw label word (1,0,…,0): the left axis always has upper label, and the right-hand error stays 1.

## A quadratic family at k=2

Prescribe the successive left labels a_r=b_r(0). Every binary choice is legal: b_0(i)=xor over r submask i of a_r, by Pascal involution. Along the next column the label at depth r is a_r xor a_(r+1). The error in column 2 is always 1. Write x_r=e_r(0), y_r=e_r(1), starting x_0=y_0=0. Then
```
y_(r+1) = y_r+1 if a_(r+1) != a_(r+2), and |y_r−1| otherwise.
x_(r+1) = x_r+y_r if a_(r+1)=1, and |x_r−y_r| otherwise.
```
Use t even and a_0,…,a_(t+1) alternating, starting a_0=0; put every later a equal to 1. At time t we have y_t=t and x_t=(t/2) mod 2. In fact in the alternating portion y_r=r, and the even-time x obeys x_(2j)=|x_(2j−2)−1|. In the subsequent s steps, for 0≤s≤t+1, the old y values contributing to x are t,t−1,…,t−s+1. Consequently the depth n=t+s error is exactly
```
(t/2 mod 2) + s t − s(s−1)/2.
```
Taking n=3m, t=2m, s=m yields (3m²+m)/2+(m mod 2). For general n choose an even t within a bounded distance of 2n/3. Thus a single seed in position 2 gives a lower bound n²/6+O(n) for the largest normalized error, while the binomial upper bound is n(n−1)/2. This proves the order of growth, not the optimal leading constant. At depth 200 the displayed family gives 6,700 times the initial error.

Replayed by inverting the prescribed boundary labels and using literal integer absolute differences for all n=2,…,200, choosing an even t maximizing the displayed family under s≤t+1, with ε=1 and C=2n²+1. Example: at n=20 choose t=14, s=6, giving 70. This arithmetic uses synthetic shell words, not prime gaps.

## Archive dictionary

* [The one-mark boundary compiler](https://github.com/eliottcassidy2000/abstract-structures/blob/ff1c53ea45409c49163e37156e5daeeca5c413c0/abstract-concepts/gilbreath-one-marked-boundary-exact-two-state-driver-compiler.md) is the edge-path case. The placement of a single mark, not only its presence, changes the transport.
* [The signed table first-hit distinction](https://github.com/eliottcassidy2000/math/blob/f18b1ed15f1eae4c60950eff9522219e9cbb019f/research/weil-collatz-signed-multiplication-table-arcs-and-exact-overlap.md) has a separate carry retained alongside overlaps. Here the two consecutive boundary labels provide the carry deciding whether the inner error register loads or releases.
* [Acyclic relay path ideals](https://github.com/eliottcassidy2000/math/blob/0ff4cd40d6240eaff5fa9c5e4d71a6bb3ec99ec0/research/weil-acyclic-relay-power-subgroups-exact-path-ideals.md) separate route lengths from local coefficient conditions. The binomial path count here is an unconditional gross budget within the separated model; it can overestimate the amount when the same binary schedule controls both receiving registers.

The result cautions against giving an unregistered “one near-extreme exception” a constant penalty in a height certificate. It neither proves that such artificial cones occur on consecutive primes nor provides a uniform cap.
