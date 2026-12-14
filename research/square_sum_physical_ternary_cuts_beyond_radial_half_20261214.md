# Ternary residue cuts beat the radial half ceiling

For every fixed positive odd center C divisible by 3, the physical conflict graph through root M has a concrete residue cut capturing asymptotically **at least 2/3 of all edges**, and often strictly more. When v₃(C)=1 it captures **every edge**, exactly. This is compatible with the [half-edge ceiling for macroscopic size cuts](https://github.com/eliottcassidy2000/math/blob/c22461c61174c9518153cc1d59afe21e66f95370/research/square_sum_radial_cut_gram_and_alternating_strips_20261214.md): a fixed residue color is not a function of the limiting real size. It does not imply a positive-density matching.

## Exact decomposition of the physical graph

For an odd center, every conflict a²+b²−z²=2C has both roots odd: their port sum is otherwise 2 or 3 modulo 4. If 3|C, both roots cannot be units modulo 3 because then z²≡2 mod 3. Color a root by whether it is divisible by 3. The edge either crosses the cut, or has both endpoints divisible by 3. In the latter case z is also divisible by 3, so necessarily 9|C. In particular when v₃(C)=1 the graph is exactly bipartite under this coloring, isolated roots included.

If 9|C, dividing a,b,z by 3 gives a bijection from the edges internal to the divisible shore to the physical graph at center C/9 through cutoff floor(M/3). The square-sum labels scale by a factor 9, preserving positivity, the exclusion of the center label, and distinctness. Thus the exact crossed count is E_C(M)−E_(C/9)(floor(M/3)), where E counts undirected physical edges.

## The ratio of root-count constants is entirely local

By the [radial law](https://github.com/eliottcassidy2000/math/blob/f816b761b24f883ce7f22115459dfe0af245911a/research/square_sum_actual_conflict_radial_density_all_tangents_20261214.md), E_C(M)∼κ_C A M/2, with A=arsinh(1) and κ_C the positive mean of the number ρ_C(k) of roots of 2u²≡C mod k. For 9|C, the function ρ at every modulus coprime to 3 is the same for C and C/9 by multiplying u by 3. Write
```
S_C=Σ_{j≥0} ρ_C(3^j)/3^j.
```
Then κ_C/κ_(C/9)=S_C/S_(C/9). Here is one justification without interchanging an uncontrolled infinite product. Go down the chain by 9 to the base center C₀ of valuation zero or one. For a unit C₀ the local generating function is 1 (nonsplit) or (1+T)/(1−T) (split); for valuation one it is 1+T. The coefficients of its formal reciprocal are bounded in each case. Convolve ρ_(C₀) with this inverse supported on powers of 3. The resulting function agrees with ρ_(C₀) on moduli coprime to 3 and vanishes at others. Its mean exists, by the known mean for ρ_(C₀) and dominated convergence in that convolution (the bound is O(X/3^j) term by term before the inverse coefficients). This is the common 3-free mean. Reinsert the local prime at any center in the chain; the local root counts are bounded for this fixed center, so the same dominated argument gives κ_C as the common 3-free mean times S_C.

For v₃(C)≥2, ρ_C(3)=1 and ρ_C(3^j)=3ρ_(C/9)(3^(j−2)) for j≥2, by writing u=3v. Hence
```
S_C = 4/3 + S_(C/9)/3 .
```
The starting values are 1 for a nonsplit unit, 2 for a split unit, and 4/3 for valuation one. Thus every S_C is at most 2, and the fraction of edges crossing the residue cut is
```
1 − κ_(C/9)/(3κ_C) = 4/(4+S_(C/9)) ≥ 2/3            if 9|C.
```
For example C=9 has limiting crossing fraction 4/5; C=27 has 3/4. The general fraction is computable from the valuation and the unit's quadratic character. The entire result concerns physical edges; it neither replaces the leading fixed-center height problem nor relies on one of the finite congruence palettes.
