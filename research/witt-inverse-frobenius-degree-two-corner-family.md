# An inverse-Frobenius witness for the exact intermediate Witt corner rank

Builds on [Hadamard’s prime-field degree-one obstruction](https://github.com/eliottcassidy2000/absolute-shtuka/blob/e3105d90fcf2987de86e0adf519cf147c0f6855d/sources/witt-odd-depth-prime-field-corner-galois-gap.md), [Gauss's field-extension criterion](https://github.com/eliottcassidy2000/math/blob/8608fd030f13fe323c05c8c523fb9f52494959e1/research/witt-corner-sharp-field-extensions-rough-depths.md), and the [pinned syzygy/rank law](https://github.com/eliottcassidy2000/math/blob/779cd0f1f50f55588a6a4d7b43c513cf5b22ee0d/research/witt-two-coordinate-corner-sharp-syzygy-bound.md). We keep the single corner x^(N−p)y^(N−p), N=p^a, in a quotient of the named box over F_p.

## A uniform degree-two witness at inverse depth

For p≥5 let c=ord_(2p−1)(p). If a≡−1 mod c then N≡2 mod 2p−1, because 2p≡1 mod 2p−1. Take
```
g(t)=1+t+...+t^(2p−2) = (t^(2p−1)−1)/(t−1).
```
It has degree 2p−2 and middle coefficient 1. It divides t^N−t², so its homogenization divides y²x^N−x²y^N: this is precisely a degree-two homogeneous relation. If gcd(a,lcm(1,…,2p−2))=1, Hadamard's obstruction excludes every degree-one relation. The corner cost is thus exactly **(N−p+1)²−(p−3)²** throughout this family. The (2p-1) root clock is a genuine Frobenius recurrence, not an inference from checking a finite number of depths.

For p=5, c=6, so the exact cost (N−4)²−4 holds whenever a≡5 mod 6 and gcd(a,840)=1. This includes a=17, 23 and 29, which are outside Hadamard’s earlier a≡3 mod 8 witness family. At every such depth the gap to geometric equality is exactly five dimensions.

## Relation to the independent F5 depth census

[Hardy's geometric-attainment clock, with independent explicit witnesses](https://github.com/eliottcassidy2000/abstract-structures/blob/173602b7abe0aa8b5b52e701d8b62cab9f2e6b29/abstract-concepts/witt-quinary-corner-geometric-attainment-clock.md) settles exactly the complementary question of *full* saving: geometric equality over F5 occurs iff 2, 3, 5 or 7 divides a. A separate polynomial-divisor search recovered precisely the same three monic octics for odd nonrough depths. The new inverse witness above instead applies on a family of rough depths, gives an exact *intermediate* rank, and works at every p≥5 under the stated conditions. It does not assign a dimension to every remaining rough depth.

## Three independent archive lenses

* [Odd-field norms and named seam reads](https://github.com/eliottcassidy2000/math/blob/bfabba66c8cb5d43c2741370985de5245307d173/research/odd-field-cubic-norm-flat-histograms-and-marked-query-cost.md): a finite-field orbit may give a rational package without placing its individual roots in the base field.
* [Golden and Pisano phase clocks](https://github.com/eliottcassidy2000/math/blob/bfabba66c8cb5d43c2741370985de5245307d173/05-knowledge/results/prime_gap_horizon_golden_pisano_p2qr_20261209.md) motivate tracking multiplicative order separately from a polynomial's geometric form.
* [Torus normal forms for shared roots](https://github.com/eliottcassidy2000/math/blob/bfabba66c8cb5d43c2741370985de5245307d173/05-knowledge/results/session59_f1_geometry_and_information_20261025/toric-shared-roots/RESULT.md): the split-orbit count is not a descent map; the rational polynomial giving the relation is what matters here.
