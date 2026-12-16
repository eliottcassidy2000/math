# Large endpoint quotients repel on one Collatz seed

Use the full signed table graph, with table size M_i=4n_i+ε after i elementary steps. Define G_i=gcd(M_0,M_i). The [single-horizon broken-gap budget](https://github.com/eliottcassidy2000/math/blob/f5cd3c25fed64fc4dc56bdafb6e65f13b07d4c9b/research/collatz-endpoint-quotient-sharp-broken-gap-budget.md) treats an isolated G_i. Two horizons on the **same seed** obey the additional bound
```
G_i G_j ≤ (11/4) M_0 · 2^(j−i)    (0<i<j).
```
In particular, if both quotients are at least δ times 2 to the power of their respective horizons, then
```
i ≤ ½ log₂((11/4)M_0) + log₂(1/δ).
```
Thus on either rail there is **at most one** proportionally large horizon beyond that threshold. Relative to its own duration, a large earlier quotient also places a quantitative cap on all later ratios. No assumptions of independence or asymptotic randomness are involved.

## Proof: pay only for the shared factor

Keep the carry C_{ij} of the intervening word, defined by
```
2^(number of E's) M_j = 3^(number of O's) M_i + ε C_{ij}.
```
The [exact overlap formula](https://github.com/eliottcassidy2000/math/blob/943cd818acf2dda0b3e47530a3bbd8ecee9c6e2f/research/collatz-signed-modular-table-exact-overlap-spectrum.md) gives gcd(M_i,M_j)=gcd(M_i,C_{ij}). In particular gcd(G_i,G_j) divides C_{ij}, while lcm(G_i,G_j) divides M_0. Multiplying proves G_i G_j≤M_0 C_{ij}.

For completeness, if the intervening word has length t and o odd steps, the [normalized carry formula](https://github.com/eliottcassidy2000/math/blob/f5cd3c25fed64fc4dc56bdafb6e65f13b07d4c9b/research/collatz-endpoint-quotient-sharp-broken-gap-budget.md) gives
```
C_{ij}/2^t ≤ 8(3/4)^o − 7/2^o,
```
since there is at least one halving between every two odd steps. The expression includes o=0 and peaks at o=2 with 11/4: after o=2 the ratio of the positive decreasing term to its negative-term correction only grows, so successive differences are negative. This yields the stated bound. Equivalently, for deficits d_i=log₂(2^i/G_i), d_i+d_j ≥ 2i−log₂((11/4)M_0). The actual intervening carry can be used instead of the universal constant, for example C_{ij}=2^(j−i)−1 on an all-halving segment.

## A sharp same-seed CRT cost for two adjacent all-halving marks

Consider t≥3 and demand that the first t+1 steps be halvings. Demand the largest quotients for those words at both horizons t and t+1: G_t=2^t−1 and G_(t+1)=2^(t+1)−1. Set P=(2^t−1)(2^(t+1)−1). These two odd divisors are coprime, so M_0=P·u, but u cannot be freely chosen. The halving word means 2^(t+1)|n_0, hence M_0≡ε mod 2^(t+3). Modulo this power of two,
```
P ≡ 1−3·2^t,    P^(-1) ≡ 1+3·2^t.
```
Thus the exact minimum possible starting sizes are
```
plus:   P(1+3·2^t),
minus:  P(5·2^t−1).
```
They are attained, because the congruence fixes n_0's halving word and the two target divisors individually divide M_0. The odd-divisor product alone is of order 2^(2t), but imposing the **same** dyadic cylinder forces order 2^(3t) in this family. At t=3 the largest paired quotients are 7 and 15; the smallest starting sizes are 2625 and 4095 (n_0=656 and 1024 respectively). This is a two-horizon example, not a universal cubic-size bound.

## Scope

The test uses actual ordered certificates from one initial table. It makes no claim that all positive trajectories encounter these oversized quotients, and a large quotient still cannot by itself prove descent. Its use is complementary to the [exact broken-gap threshold](https://github.com/eliottcassidy2000/math/blob/f5cd3c25fed64fc4dc56bdafb6e65f13b07d4c9b/research/collatz-endpoint-quotient-sharp-broken-gap-budget.md): that threshold can exclude breaks at one named horizon; this bound prevents counting several late confirmations as independent on a fixed seed.
