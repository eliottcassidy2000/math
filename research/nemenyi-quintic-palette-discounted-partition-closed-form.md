# The quintic two-exception partition budget has a closed form

The [quintic exact-probability probe](https://github.com/eliottcassidy2000/math/blob/c1c14a7e4e46556ab0001090d71330b9595cf6b0/research/euler-palette-quintic-one-probe-partition-budget.md) has s ordinary types and f=0,1,2 exceptional ones, whose partition codes repeat every part five times. Write w_i for increasing weights of all partitions, with ties and the empty partition. The exact minimum generator count, for every odd prime p, is
```
10 [ Σ_(i=1)^s w_i + Σ_(i=1)^f ceil(w_(s+i)/5) ].
```
In particular the two-exception minimization requires no pair search. At p=11 the first excluded thresholds are both 6, so two distinct weight-two partitions code the exceptions and the actual cost is 1,030 generators.

## Removing weighted codes without searching the identities

The following deletion formula works for any nondecreasing list of nonnegative integer weights, with named entries so ties are retained. Remove distinct named entries of weights a₁≤⋯≤a_f. Then the sum of the s cheapest survivors is
```
Σ_(i=1)^s w_i + Σ_(j=1)^f (w_(s+j)−aⱼ)_+.
```
Let P(x)=#{weights≤x} and K(x)=#{aⱼ≤x}. At height x the sum of the s smallest weights is represented by the integral of (s−P(x))_+; deletion replaces P by P−K. The increment of the integrand is exactly
```
Σ_(j=1)^f 1{aⱼ ≤ x and P(x)<s+j}.
```
Indeed when P(x)≤s it equals K(x), and otherwise it equals max(0,K(x)−(P(x)−s)). Integrating each indicator gives the claimed positive part. This also proves the formula at every tie because endpoints do not affect the integral.

For a repeated-part multiplier d, an exceptional code costing h units has excluded ordinary weight dh. After sorting the physical exceptional weights h_j, each j therefore adds independently h_j+(w_(s+j)−d h_j)_+, minimized at h_j=ceil(w_(s+j)/d) with value ceil(w_(s+j)/d). The only possible obstruction is that there must actually be enough distinct partitions at each chosen physical weight. For quintics d=5 and f≤2. The weight-one or weight-zero bottleneck cannot arise in the f=2 branch: it first occurs at p=11, with s=(p²−1)/5≥24, whereas the cumulative count through weight five is only 19. Thus both rounded physical weights are at least two; every weight at least two already has two distinct partitions. If the chosen weights differ, distinctness is automatic. The companion blocks in the linked proof realize these named assignments exactly.

For reference the minimum generator counts at p=3,5,7,11,19,31 are 10,90,260,1030,4650,16950. Compute w_i by the ordinary partition recurrence or by multiplying the generating factors (1−z^j)⁻¹ and cumulatively repeating each weight. The same deletion lemma applies to other equal-multiplier exceptional bins whenever their rounded weights have sufficient partition capacity. The [quartic boundary-layer asymptotic](https://github.com/eliottcassidy2000/math/blob/2038ee95598dc4bd7b250dca9cf0b2b46ac09dd0/research/nemenyi-quartic-palette-partition-budget-asymptotic.md) gives the quintic leading growth (12/π²)p² log²p, since s∼p²/5 and each unit costs ten generators. This prices an exact finite oracle, not sampling or primality.
