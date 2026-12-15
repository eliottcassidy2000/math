# Two skipped Gilbreath outputs beat an interval on one intermediate address layer

**Exact counterexample to layerwise optimization, not to summed-bit optimization.** Let N=2^k, k≥2. For an output start set A, put
```
C_b(A) = sum_(0≤u<N) | A + {v in [0,u] : v_2(binomial(u,v))≤b} |.
```
The [all-borrow calculation](https://github.com/eliottcassidy2000/math/blob/67f0cd6a4458e6e1bed5a1952b52b14e414992e9/research/gilbreath_shared_carry_all_borrows_exact_saturation_and_block_decoder_20261215.md) identifies this as the formal named-address count at modulus 2^(b+2); the bit cost is the sum through layer b. The [interval theorem](https://github.com/eliottcassidy2000/math/blob/e1824508aab3b11f65c3f27ab981d95ac7c295ef/research/nemenyi_gilbreath_consecutive_outputs_uniquely_minimize_mod4_carry_bank_20261215.md) proves optimality at b=0, in the wide regime at any b, and at the terminal layer. Below is an intermediate narrow-width reversal.

## Exact formula for the second-to-last layer

For I={0,1} and A={0,2},
```
C_(k−2)(A) − C_(k−2)(I) = (2^(k+1) − 5 − 3^(k−2))/2 .
```
It is positive through k=7 and negative for all k≥8. At depth 256, modulus 256, the consecutive pair needs **33,152 addresses**, and the skipped pair **33,041**, a savings of **111**. It does **not** save bits: summing through that layer gives 170,261 versus 171,030, or 769 extra bits for the skipped pair. Direct replay also finds fewer addresses for the skipped pair one layer earlier at depth 256 (margin 135 at modulus 128); the displayed theorem concerns the second-to-last layer.

## Proof

To be missing at this layer, a subtraction v from u must borrow at all k−1 lower bits. Its first outgoing borrow requires u even and v odd. Its last borrow must close at the top bit, so u has top bit 1 and v top bit 0. At each intervening bit a borrow continues exactly when the v bit is at least the u bit. Thus all rows are full except possibly
```
u = N/2+2m,   0≤m<M=2^(k−2).
```
In such a row the holes are H_m={2j+1: 0≤j<M, j contains every bit of m}. In particular all the even offsets occur. Adding I fills the full interval [0,u+1] in every row. Adding A to a full row of u≥1 also fills its larger hull [0,u+2]; u=0 uses just two addresses for either start set.

In the special even high rows, A still fills every even address. At the left end 1 is missing iff m=0. At the right end u+1 is missing iff u=N/2, again m=0. At internal odd addresses a hole remains exactly when both x and x−2 belong to H_m. Summing these interior holes over m gives
```
J_l = sum_(1≤j<2^l) 2^popcount(j & (j−1)),    l=k−2.
```
Indeed a mask m can be any submask of that intersection. Split j at 2^(l−1): the low half contributes J_(l−1), the high half contributes 2J_(l−1) apart from the seam j=2^(l−1), which contributes 1. Therefore J_l=(3^l−1)/2. There are N−1 extra full-hull addresses from adding A instead of I, and 2+J_l holes, giving the formula. Its sign switches at k=8, since for k≥8 the exponential 3^(k−2) grows faster than 2^(k+1)−5.

Thus set size and per-site precision have to stay separate. The [four-zero carry atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/figurate-four-zero-grid-curried-gilbreath-carry.md) maintains aligned and shifted overlaps as distinct reads. Here repeated borrows turn that distinction into odd-address holes, and a skip overlaps the holes themselves. This formal counterexample does not assert any control of the signs on consecutive primes or a result at the Gilbreath wall.

**Replay:** calculate v₂(binomial(u,v)) as popcount(v)+popcount(u−v)−popcount(u), test the two offsets at every site, and compare layers. At k=7,8,9 the exact second-to-last differences are +4, −111, −584.
