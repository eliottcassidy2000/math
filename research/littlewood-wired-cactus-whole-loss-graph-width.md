# The whole loss graph of an equal-power cactus

This extends the [cactus zero-endpoint law](https://github.com/eliottcassidy2000/math/blob/fcaec2eef41071a87fe2d5d14a0e3187691b2580/research/cauchy-wired-repair-girth-and-cactus-width.md) and the [balanced complete two-row whole-graph law](https://github.com/eliottcassidy2000/math/blob/67a9cc5c70c416bff7b9b35bb1a93a3c6f30cc3c/research/moonshine-balanced-two-row-entire-loss-graph-width.md). Give each column margin P=p^a and each row a margin divisible by P. Assume a zero-loss state exists. Width means the maximum absolute change in an individual cell between two states, not the number of elementary squares.

Let the active cycles have lengths 2k_1,...,2k_m, excluding cycles whose entries are forced. For loss cap L and width B=p^(a−b), 0≤b≤a, **the entire graph is connected iff**:
1. Every k_i b≤L.
2. There is no nonzero vector c with 0≤c_i<b, T=Σ k_i c_i≤L, and T+k_i(b−c_i)>L for every i with c_i>0.

The empty board of active cycles has one state. If all m≥1 active cycles have the same length 2k and D=floor(L/k), the minimum whole-graph width is **p^(a−min(a,ceil(D/m)))**. The zero states alone need only p^(a−min(a,D)). At p=2,P=8, a square plus a hexagon with L=6 gives widths four and two, respectively. In cycle coordinates, the state (4,4) has loss five and cannot change either nonzero coordinate at width two. At L=7 that obstruction disappears and the whole graph connects at width two.

## Why the cactus is a product here

At a cut vertex the total in each incident block is forced by the signed margin sum of the branch attached through that vertex. The zero-loss state assigns each column whole to one row. Thus even at a cut column only one block can receive its P, while all other blocks receive zero; at a cut row every block receives a multiple of P. Any cycle containing a zero-margin block column, a zero-margin block row, or a row of block margin 2P is forced: the corresponding zero or full edge propagates around the cycle. The remaining cycles have margin P at every vertex. Bridges are forced. Each active cycle has alternating cells z_i,P−z_i with 0≤z_i≤P. By Legendre its loss is k_i c_i, where c_i=0 at the two endpoints and c_i=a−v_p(z_i) otherwise. This keeps the cut-vertex block totals fixed, rather than treating all shared columns as independently available.

## Connectivity criterion

A zero coordinate cannot first move at width B unless k_i b≤L, since any newly partial value within B of an endpoint pays at least b per column. If b=0, every state is adjacent to every other and the criterion is immediate. Otherwise, a coordinate of cost c_i≥b can be driven to zero without ever increasing its cost: use steps of size p^(a−c_i)≤B towards an endpoint. With all remaining costs below b, any nonzero coordinate i changes for the first time only at cost at least b, since its old value is divisible by p^(a−c_i)>B and no allowed increment has such a large p-valuation. If condition 2 fails, no first change of any originally positive coordinate can fit, even if zero coordinates have been changed or a batch changes several coordinates. Thus this state cannot reach a zero state. Conversely if 2 holds, choose a positive coordinate whose increase to b fits the cap, and drive it to an endpoint in B-steps. Every value stays divisible by B, so no step pays more. Iterate, then exchange zero endpoints one cycle at a time using condition 1. For non-power widths the same argument uses the largest p-power ≤B: any smaller-than-next-power increment has no more p-divisibility, so intermediate integer widths do not change the threshold.

## Equal lengths and verification

With k_i=k and b≤D, the cheapest increase acts on a largest positive c_i. The worst possible sum of the other coordinates is (m−1)(b−1), so b is sufficient when m(b−1)+1≤D; b=1 has no positive vector below b, and D=0 gives only b=0. If b≥2 and that bound fails, choose one c_i=b−1 and distribute D−b+1 among the others at caps b−1. The total is D, and no positive coordinate can be raised. If b>D, condition 1 fails. This gives the closed form.

Exact breadth-first connectivity matched the criterion in 957 cases, including mixed square–hexagon and hexagon–octagon boards, at p=2,3 and a=1,2,3. This is an arithmetic graph of feasible allocations. It is not a VOA construction. The useful first-hit analogue is that an endpoint certificate does not tell you whether *every* legal interior starting state can reach it under the same width and cap.

## Bit-polynomial threshold and explicit obstruction

Independently, [Cauchy obtained the same full connectivity criterion](https://github.com/eliottcassidy2000/math/blob/12bcb34cec84cc8fa918d52d15a83196ca28ab27/research/cauchy-wired-cactus-entire-loss-graph-width.md). It need not be implemented by scanning all charge vectors. Put H=aΣk_i (so cap L can be clamped to H). For each possible obstructing total t=1,...,L, set R=L−t. A coordinate is either zero or may range from 1 through b−1−floor(R/k_i), since then and only then its promotion costs more than R. In other words choose
```
0 ≤ c_i ≤ max(0,b−1−floor((L−t)/k_i)),     Σ k_i c_i = t.
```
This is bounded subset sum, with integer target at most H. For each weight k_i and each residue modulo it, compute the next reachability array by a Boolean sliding window of the permissible length. This costs O(m H) per t, O(m H²) for a trial b, and O(m H² log(a+1)) for the exact width by monotonicity (apart from elementary integer arithmetic). The bound is polynomial in the explicit graph size and the bit length of P; neither the number of states nor the numerical value of P enters. For a failed test, backtracking the chosen c_i and taking z_i=p^(a−c_i) at positive coordinates gives a concrete separated state. The bounded-sum test agreed with direct charge-vector enumeration in 840 trials.
