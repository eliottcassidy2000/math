# Dyadic radial–angular comparison has one unavoidable sign carry

Use the [exact dyadic norm disk](hadamard_sunrise_dyadic_inert_norm_and_density_23_48_20261212.md) and [orbit count](hadamard_sunrise_dyadic_tate_splitting_and_norm_orbit_20261212.md). Put O=Z₂[θ] for θ²−θ+1=0, so Tr θ=1. The height is H=T−9=2N(W). Fix one admissible valuation j=2m+1 in the deep disk, so W=2^m w, w∈O^×, and the radial unit is h=H/2^j.

Two exact nonzero heights H,H' of that depth have **identical ratio-prefix sets** through precision n=v₂(H−H')−m−1 and **disjoint** sets at every greater precision. This is true with the same common ratio readers, but without an extra fixed divisor. For n≤m all w are indistinguishable. For n>m, two exact witnesses with the same prefix must satisfy w'/w∈1+2^(n−m)O, and hence h'/h∈1+2^(n−m)Z₂. Conversely the norm on 1+2^l O surjects onto 1+2^l Z₂ for every l≥1, by the trace digit calculation in the preceding note. Choose a norm lift of h'/h in that group and multiply **every** witness by that one value; this pairs their prefixes at depth n. The necessary and sufficient inequality becomes v₂(H−H')≥n+m+1.

## A section preserving all read depths, but not multiplication

Write h uniquely as (−1)^ε 5^z with ε∈{0,1} and z∈Z₂. Choose γ∈1+2O with Nγ=−1. Set α=exp(θ log 5)∈1+4O, so Nα=5, and let
```
 s(h)=γ^ε α^z,       w=s(h)·η,    Nη=1.
```
This gives independent radial and angular coordinates as *sets at every precision*. In fact s(h')/s(h)−1 has exactly the same dyadic valuation as h'/h−1: for equal sign this follows from the leading log digit and θ a unit; for different signs both valuations are one because norms of a 1 mod 4 element are 1 mod 4. At precision l, two products agree if and only if both their radial and their angular coordinates agree modulo 2^l: necessity for the radial coordinate follows by taking norms, and then division gives the angular condition. The converse follows by multiplication.

The section cannot be chosen multiplicative: a homomorphic image of −1 would have order dividing two in the field K, so would equal ±1, both of norm +1. In the explicit section the defect is γ² on exactly the pairs with both signs negative, and is 1 otherwise. The two choices of sign therefore insert a single carry in the norm-one coordinate. Its first nontrivial depth can also be read exactly: γ∈1+2O and Nγ≡3 mod4 force Tr((γ−1)/2)≡1 mod2. The latter reduces to either nontrivial F₄ element, so γ²−1=4(a+a²) for a=(γ−1)/2 has valuation exactly 2. Thus the carry never affects the first unit digit, but necessarily appears at depth two in the angular register. This is a coherent local norm comparison, not an arithmetic height bound on global points.
