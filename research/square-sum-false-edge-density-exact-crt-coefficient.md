# Exact leading density of the false edges at a fixed odd scale

The [first-edge CRT criterion](https://github.com/eliottcassidy2000/math/blob/58dc94576bb90ed2d61ee011a522bb8812f79998/research/square-sum-odd-scale-lift-crt-first-false-edge.md) and [Pell failure clocks](https://github.com/eliottcassidy2000/math/blob/345b4084f7b61d1f33c403bd5449d836b20d2a95/research/square-sum-odd-scale-pell-failure-clocks-and-density.md) ask where an induced window first fails. In the complementary limit, hold odd m>1 fixed and let the two source shores be copies of [1,H]. The number of unordered same-shore false edges on each is
```
 E_±(m,H) = ((2√2−2)/3) (ρ_±(m)/m) H^(3/2) + O(ρ_±(m) H),
 ρ_+(m)=#{z mod m²:z²=−1}, ρ_−(m)=#{z mod m²:z²=1}.
```
The implied constant can be taken absolute for m>1 and H≥1. In particular when the plus shore is not empty, its leading count equals that on the minus shore, even though their first edges can be very different. There are 2^ω(m) roots for the minus shore, and precisely that many for the plus shore if all prime factors are 1 mod 4, otherwise none. This is an asymptotic in growing board size, and not the earlier density-one result as the scale grows.

For any integer sum s, the number of unordered distinct pairs in [1,H] of sum s is half the number of ordered pairs after removing the at-most-one diagonal pair. Therefore it equals (H/2) f(s/H)+O(1) on all integer s, where f(t)=max(0,min(t,2−t)). For a positive root z in one of the named classes, s=z²/m² plus a constant of magnitude ≤1. The Lipschitz property of f lets us replace s/H by z²/(m²H) at cost O(1) per counted root, including the small endpoint changes. Each residue class of z mod m² then samples the fixed function f(u²) on a mesh m/√H, up to an initial shift in that mesh. The function has bounded variation, so the sum differs from the integral divided by mesh by an absolute constant (also when the mesh is larger than the support). Different positive z give distinct s; no duplicate edge is counted. Finally
```
 (1/2) ∫_0^√2 f(u²) du
 = (1/2)[∫_0^1 u² du + ∫_1^√2 (2−u²)du]
 = (2√2−2)/3.
```
All differences from rounding, excluding self-edges, and endpoint inclusion are inside O(ρH) (the number of sampled roots is O(ρ(1+√H/m))). The coefficient therefore factors into the same triangular pair occupancy from both shores and the distinct quadratic CRT register. An equal leading coefficient does not imply equal small-window edge patterns.
