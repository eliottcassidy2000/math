# Five erased elliptic trace lanes require at least 25 lanes

The [24-lane optimum for four erasures](https://github.com/eliottcassidy2000/math/blob/cc9b6ff14d807d8b2e576a1049ef19e32e971ca3/research/shannon-elliptic-four-erasure-exact-24-two-port-lift.md) cannot survive a fifth. With the [27-lane construction](https://github.com/eliottcassidy2000/math/blob/857b1ab72aa145ddc8904932042fdaf51f3dbecb/research/hardy-elliptic-four-five-erasure-transitive-twenty-seven.md), the unrestricted interval is **25–27**. Moreover, any 25-lane solution has all nine named rows of weight eight and is a self-orthogonal binary [25,9,≥8] code with one of four column-degree profiles below. This is a finite coverage problem for determining isogeny from cofinite exact trace streams.

Let C be the binary row span and let R_i be the support of the i-th named CM row. Ambient minimum distance and the minimum distance of every eight-dimensional projection onto R_i^c must be at least six. This is the usual criterion for retaining all named spans after five erasures.

1. **No weight-six row in a bank of length ≤27.** A weight-six row would be disjoint from every other row, since it must retain six coordinates outside each other named support. Not all nine rows can have weight six and be disjoint. Remove the isolated six columns and then project outside any other row, of weight at least seven. The remaining seven-dimensional code still has distance at least six, on at most 14 columns. The elementary Griesmer residual bound rules this out: 6+3+2+1+1+1+1=15. The residual step uses a minimum-weight word of weight d; after puncturing its support the dimension drops by one and the distance is at least ceil(d/2), since either representative in a coset has at most floor(d/2) of its nonzero positions on that support.

2. **No distance-six dimension-eight code on ≤16 columns.** Use the same residual step once to get dimension seven and distance ≥3 on at most 10 columns. Radius-one packing is impossible, since 2⁷(10+1)>2¹⁰ (and shorter lengths already fail the same bound). Hence every named support in an n-lane bank leaves at least 17 positions, so w_i≤n−17. At n=24 this makes every row weight seven; pair intersections are at most one. But 63 incidences in 24 columns give at least 2·63−3·24=54 pair incidences, greater than 36. This proves the lower bound 25.

3. **At length 25, all nine weights are eight.** Let b of the rows have weight eight, the rest seven. The total pair incidence is at least 51+2b (use binomial(d,2)≥2d−3 in each column) but at most 36+binomial(b,2). For 0≤b≤8 the lower bound is strictly larger. For b=9 intersections are at most two. Intersection one would create a weight-seven word in an outside code of length 17, dimension eight, distance six. Puncture the support of that word: the resulting code has dimension seven (the kernel is exactly its span, since two different nonzero words of weight ≥6 in seven positions cannot have their sum also of weight ≥6) and distance at least 6−floor(7/2)=3 on ten positions. Radius-one packing again fails. Thus every intersection is 0 or 2. The Gram is zero. A weight-six word in C would have to avoid every named row, as it is not itself a named row, which is impossible on a bank of nonzero lane columns. Evenness gives minimum distance at least eight.

## Four remaining degree profiles

Let d be a column's load. The total incidences are 72. The pair total is even and lies between 69 and 72, so it is 70 (one disjoint row pair) or 72 (none). The excess above 69 is the sum of (d−2)(d−3)/2. A singleton or a four-load column contributes 1; a five-load column contributes 3; higher loads cannot occur.

The cases with 24 odd-load columns are impossible: the XOR of all nine rows would be a codeword supported on precisely those columns, and its dot product with any row would read just that row's bit in the sole omitted column. Self-orthogonality would make that column zero. Solving the remaining degree and excess equations leaves:

| Pair total | Column loads (multiplicities) |
|---:|---|
| 70 | 2×4, 3×20, 4×1 |
| 72 | 2×5, 3×19, 5×1 |
| 72 | 1×1, 2×3, 3×19, 4×2 |
| 72 | 2×6, 3×16, 4×3 |

Here “2×4” means four columns of load two. Thus there are **four profiles**, three of them at pair total 72. The all-row XOR has weight 20 in the first three and 16 in the last. These are necessary constraints, not constructions.
