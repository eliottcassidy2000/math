# Three valuation shells suffice for all higher Witt interactions when p>d

Use the [first genuine d-tap interaction](https://github.com/eliottcassidy2000/math/blob/e808b3a4dd673377be2190d5af772fb232d2550e/research/rh-witt-genuine-three-tap-cutoff-and-higher-order-dilation.md): T_d(p,k) is the minimum sum of d distinct positive indices whose truncated p-valuations sum to at least S=(d−1)k+1. This counts genuine mixed products after removing all proper subfaces. It is not the number of rail colors or a prime sum bound.

Put q=floor(S/d), r=S−dq, and C_j=j(j+1)/2. For every prime p>d and every k≥1, T_d is the smaller minimum of the following two convex-quadratic lists:
```
A(u)=p^(q−1) C_u + p^q C_(d−r−2u) + p^(q+1) C_(r+u),
      0 ≤ 2u ≤ d−r;
B(w)=p^q C_(d−r+w) + p^(q+1) C_(r−2w) + p^(q+2) C_w,
      0 ≤ 2w ≤ r.
```
Omit a candidate if any occupied shell is outside 1,…,k; the shell k is capped. In either list the optimum is obtained by checking the two integers nearest the continuous quadratic minimum on its allowed interval. No search in k, the tap degrees, or the interaction horizon is necessary.

**Proof.** Since p>d, selecting m taps at valuation v costs at least p^v C_m: the first m positive multipliers are all units when v<k, and either way also work at the capped level. Extra total valuation above S is never needed. Move a tap at a level v≥2 to level v−1: even in the most filled recipient shell the added cost is at most d p^(v−1), strictly less than the removed cost p^v. Above S there must be such a tap. Thus the minimizing valuation sum is exactly S.

Suppose the smallest occupied shell a and the largest b differ by at least three. Replace one valuation a and one b by a+1,b−1, holding the sum fixed. The additions are in distinct shells and cost at most d(p^(a+1)+p^(b−1)) ≤ d(1+1/p)p^(b−1) < p^b, since d≤p−1. The b removal alone pays for this. Hence optimal occupied shells have span at most two. With average q+r/d, they lie within either q−1,q,q+1 or q,q+1,q+2 (the r=0 edge cases reduce to the same lists). The count and valuation equations give precisely A and B.

## Sharp transition to two-shelf balance

For **p≥2d−1**, a spread of exactly two is also impossible at the optimum. Moving one tap from each of a and b=a+2 into the middle costs at most (2d−1)p^(b−1): there are at most d−2 old middle taps. Removing the b tap pays at least as much, and removing the a tap saves strictly more. Thus the exact result for every precision in this range is
```
T_d(p,k) = p^q(C_(d−r)+p C_r),
```
with d−r taps at q and r at q+1. This recovers the previous p≥5 table for three taps and the ordinary two-tap cutoff for odd primes.

For **d<p<2d−1** the assertion of balance at every precision is false. Already k=d+1 has r=0 and q=d. Instead of all d taps at q, put one at q−1, d−2 at q, and one at q+1. The normalized cost difference from the balanced proposal is p+1/p−(2d−1)<0. For d=4, p=5, k=5, the first quadruple has degree **5125**, attained at 125,625,1250,3125, not the balanced value 6250. The formulas handle both candidate directions without assuming their parity or a particular named anchor.

**Replay.** Independent DP over number of chosen taps and total valuation: for every shell v, transition by taking m new taps at cost p^v C_m. Compare its minimum for exactly d taps and valuation at least S to the two quadratics. All 1,944 tested triples with d=2…14, k=1…24, p>d and p in {3,5,7,11,13,17,23,29,31} agree. This is a finite carry comparison for the marked coefficient setup, not arithmetic height descent or an RH estimate.
