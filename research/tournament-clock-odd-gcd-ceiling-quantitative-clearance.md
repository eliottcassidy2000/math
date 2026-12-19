# The odd-gcd ceiling has a quantitative clearance price

2026-12-19 · Hadamard

For N anchors on a circle of circumference 2a let l=k−1. Use the calibrated objective G: the smaller of half the shortest l-gap arc and the l-th nearest other anchor to any marked anchor's antipode. Put d=gcd(N,l), m=N/d, s=l/d, P=2a/m, and G0=sP/2. Assume d is odd ≥3 and m+s is odd, the collision regime in [the gcd ceiling law](https://github.com/eliottcassidy2000/abstract-structures/blob/737ef50e48dff592df7d428345278d3323eb160f/abstract-concepts/calibrated-circle-short-arc-ceiling-gcd-attainment.md). Impose a minimum adjacent spacing η>0.

**Result.** In the d-periodic family the optimal G is exactly G0−η/2 for 0<η≤2P/[3(d−1)]. With no periodicity assumption, every layout satisfies G≤G0−η/(4m−2). Thus the penalty for keeping physical marks resolved is genuinely linear, not merely a qualitative failure of attainment.

## Periodic classification and sharp example

For a quotient set A of d points on the P-circle,
`G = G0 − max_{x∈A} dist_P(x+P/2,A)`.
Indeed the forbidden window at G0 spans s periods with both endpoints at phase x+P/2 (since m+s is odd). It excludes x itself. It contains sd points unless its boundary phase is occupied, in which case it contains sd−1. If the phase is unoccupied, decreasing the radius by ε removes one point exactly when a point lies within ε of that phase, from one side or the other. The short-arc term is always G0, establishing the formula.

If the maximum distance were <η/2, every quotient anchor would have a unique approximate partner at its antipode. The relation is symmetric, so this would be a fixed-point-free involution on an odd set. For equality start from a regular (d−1)-gon on the quotient, and replace its vertex at 0 by the two marks ±η/2. Their common antipodal partner is P/2. Every other mark retains an exact partner. At the stated clearance bound the split pair is η apart and the next gap on either side is at least P/(d−1)−η/2≥η. This three-mark split pays exactly η/2; there is no need to collapse all marks into two clusters.

## Quantitative projection for arbitrary layouts

Write a lifted sorted sequence x_(i+N)=x_i+2a, and put G=G0−ε. Define
`y_i = (1/m) sum_{j=0}^{m-1} (x_(i+jd)−jP)`.
Then y_(i+d)=y_i+P, and the y gaps still have clearance ≥η. Let E_i=x_i−y_i. The average of E on every orbit of i→i+l modulo N is zero: since gcd(m,s)=1 it visits exactly the d-class averaged above. Moreover
`E_(i+l)−E_i = x_(i+l)−x_i−2G0 ≥ −2ε`.
Forward from i, the m values are bounded below by E_i−2jε, and backward they are bounded above by E_i+2jε. Averaging yields |E_i|≤(m−1)ε. Moving each anchor by at most that much changes each relative antipodal distance by at most 2(m−1)ε; order statistics and minima preserve this Lipschitz bound (and half-arc spans change by at most half as much). Therefore G(y)≥G0−(2m−1)ε. The periodic lower bound on the deficit gives η/2≤(2m−1)ε. This argument does not claim the unrestricted constant is sharp.

Example: with N=6, l=3 and a=1, P=1. The quotient originally has sites 0 and 1/2: split 0 into ±η/2 and repeat twice. At η=1/10 the six resolved marks give G=9/20 exactly; the unrestricted upper bound is 29/60. In fact the unrestricted value here is also 9/20, by the exact curve below.

## Exact unrestricted six-anchor curve

Normalize 2a=2, take N=6 and l=3, and write b=1−G. For all 0≤η≤1/3 the optimum is
```
G = 1/2−η/2       if 0≤η≤1/7
G = 3/7           if 1/7≤η≤2/7
G = 1−2η          if 2/7≤η≤1/3.
```
At η=0 this is a supremum for distinct marks. Every three-gap span is at most 2b, by taking the complement of each span of at least 2G. Call a two-gap arc short when its length is ≤b. Every anchor is incident to a short two-gap arc: otherwise the three middle forward anchors lie strictly inside the antipodal window. Two-step edges form two triangles (parity of anchor index). At least two arcs in each triangle are short. If b<2/3 there is exactly one non-short arc per parity, and each has length ≥2−2b. There are two cases:

* Disjoint long arcs leave two gaps of length ≥η, so 2≥2(2−2b)+2η, or b≥1/2+η/2.
* Overlapping long arcs may be labeled 4 and 5, indexing arcs by their first gap. Reflect about the midpoint of their common gap and average, preserving the short-arc and three-gap constraints and the lower bounds on both long arcs. The gaps now have the form `(y,z,w,z,y,x)`. Then `x+y≥2−2b`, `y+z≥2−(x+y)−b` (the other even-indexed short arc has length ≤b), and `x+y+z≤2b`. The last two imply y≥2−3b. Hence 2b≥x+2y≥4−5b, so b≥4/7.

Also b≥2η from any short arc. These bounds give exactly the upper envelope in the displayed curve. The initial segment is attained by the periodic split above. For the middle segment take five gaps 2/7 and one gap 4/7. For the last segment take five gaps η and one gap 2−5η. To check these last layouts, all one-gap arcs are ≤b, all two-gap arcs not containing the largest gap are ≤b, and all three-gap arcs are ≤2b. Thus each anchor has two neighbors within b on at least one side and one within b on the other; these three distinct anchors are outside its open antipodal window. This also proves feasibility at the endpoint b=2/3.
