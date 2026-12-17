# Exact probe-count versus diameter for Pascal tilt

The [Pascal-tilt pair law](https://github.com/eliottcassidy2000/math/blob/4f925366fcebbb9d1459914f5e7fbe430e7821b4/research/gauss-gilbreath-pascal-tilt-dyadic-lanes.md) says that the first correlated pair sits at the least power of two ≥d. With up to k≥2 physical sites, the exact first detecting diameter is
```
min { e≥d : 2^popcount(e)≤k }.
```
Here the innovation bias is nonzero, and "detecting" means that the joint law differs from a fair independent law, equivalently that some nonempty XOR of the selected sites has nonzero signed mean. The result concerns the model only. For example at d=13 the first diameters for two, four, and eight sites are **16, 14, and 13**.

## Exact weight at each vanishing order

If a nonzero polynomial F over F₂ has exact order e at z=1, then wt(F)≥2^popcount(e), without any upper bound on its degree. Write F(z)=A(z²)+zB(z²), with disjoint coefficient slots. At z=1+t this is
```
(A+B)(1+t²) + t B(1+t²).
```
The two terms occupy distinct parity positions in t. If e=2a, A+B has exact order a at z=1, so wt(F)=wt(A)+wt(B)≥wt(A+B)≥2^popcount(a) by induction (e=0 starts with weight at least 1). If e=2a+1, B has exact order a and A+B has order at least a+1, counting the zero polynomial as infinite order. Thus A and B each have exact order a. For a=0 each has weight at least 1; otherwise induction applies to both. This proves the lower bound including odd e=1. Equality is attained by the Pascal stencil (1+z)^e, supported on the submasks of e.

Now a detecting XOR has a nonzero stencil divisible by (1+z)^d by the cited Walsh law. Shift its smallest occupied index to zero, preserving degree at most the physical diameter and preserving its vanishing order. That order is some e≥d, and the number of occupied sites is at least 2^popcount(e). Conversely use the corresponding Pascal stencil at the minimizing e. Its quotient is (1+z)^(e−d), so its signed bias is b^(2^popcount(e−d)) under innovation bias b, which is nonzero. This proves the frontier rather than just an upper recipe.

For the unanchored prime-residue version of the model replace d by d+1. The same extremum also holds when the initial residue is fixed **if only even XOR stencils are allowed**: global complementation leaves these XORs invariant, so their Walsh means do not change. Without that proviso a fixed first residue itself would be a trivial single-site detector. This is a quantitative version of the distinction between reading one residue and reading an invariant relation on a marked tape.
