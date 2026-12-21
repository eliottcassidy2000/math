# Exact exponent and Frattini layer of an acyclic relay group

This adds the power test to the [endpoint ideals](https://github.com/eliottcassidy2000/math/blob/cd240807e4c209be9211e60f0885b82ff41d8f46/research/euler-relay-network-all-endpoint-ideals.md), [lower commutator filtration](https://github.com/eliottcassidy2000/math/blob/3e63219b42aefd0270f97024058103b91a8f0569/research/hardy-directed-relay-lower-central-all-path-length-filtration.md) and [upper padding law](https://github.com/eliottcassidy2000/math/blob/e9d4bb69d2988266673851e7713662bb4d22b147/research/gauss-acyclic-relay-upper-central-series-padding.md). The original allowed arrows form a DAG on finite cyclic heights h_v, optionally with several copies per vertex. An arrow v→w has cost max(0,h_w−h_v). For each nonempty path π define its remaining precision L(π)=h_terminal−(sum of arrow costs). Negative or zero precision means the path transmits nothing. The shear group U=1+J has exponent p^E, where
```
E = max { j + L(π) : π has exactly p^j arrows and L(π)>0 },
```
with empty maximum zero. Only prime-power lengths need be read. This holds also at p=2 and for arbitrary positive vertex multiplicities.

## Upper bound and an exact witness

For t≥0,
```
(1+x)^(p^t) = 1 + sum_{1≤k≤p^t} binom(p^t,k) x^k,
v_p binom(p^t,k)=t−v_p(k).
```
The valuation follows by writing the coefficient as (p^t/k) binom(p^t−1,k−1); the latter binomial is prime to p since p^t−1 has all digits p−1 in base p. Each monomial entry of x^k follows a concatenation of k endpoint blocks. Replace each block by a cheapest original path; their concatenation is a path, not a repeated walk, since the graph is acyclic. Its cost is no greater than the valuation of that product. In a block ending at w, a nonzero term after multiplication by the binomial coefficient therefore requires L(π)>t−v_p(k). The last p^(v_p(k)) original arrows of π form a suffix ending at w and cannot have higher cost than π. Consequently such a term would imply E>t. Every element is thus killed by p^E.

For a path of p^j arrows attaining E, put x only on those consecutive arrows, in one named coordinate per vertex, each coefficient equal to its minimal power of p. This belongs to J. For the path's endpoint block the only nonzero matrix-power term is the one of degree p^j. Since E−1≥j, in (1+x)^(p^(E−1)) that block has exact valuation cost(π)+E−1−j=h_terminal−1. Nothing cancels it. The claimed exponent is attained by an explicit chain element, regardless of other arrows in the network.

In particular one may compute the answer by dynamic programming over exact original path lengths up to the largest p-power not exceeding the number of vertices minus one; no finite group enumeration is needed.

## The Frattini layer is a different power read

The established lower-central formula gives [U,U]=1+J². Modulo that subgroup the group law is additive on J/J², so the image of U^p is p times that module. The usual Frattini identity for finite p-groups gives
```
Φ(U)=1+(J²+pJ).
```
At an endpoint let D be the shortest path cost and D₂ the shortest cost with at least two arrows (infinite if absent), truncated at the target height. The elementary readout U/Φ(U) gets one binary/prime digit for each scalar block with D<h_target and D<D₂, and none otherwise. Multiply by both endpoint multiplicities for rectangular blocks. Thus minimum generator number is a direct sum of essential-arrow counts at minimal precision, even when the exponent is determined by a long chain.

For p=3 take the four-vertex chain at heights (2,2,2,2) or (2,2,1,2). Both have nilpotence class three and maximal height two; their exponents are 27 and 9. The three-arrow path retains two digits in the first but only one in the second. This separates the power test from the lower/upper series even with equal class and maximum height. No claim is made about the ordinary automorphism tower on the ambient affine group.

Finite check: all 128 three-vertex weighted DAGs with heights 1 or 2 at p=2 or 3, and all 64 four-vertex DAGs in topological order at constant height 1 and p=2, were tested by enumerating all 4,229 group elements across them and comparing exact power orders.
