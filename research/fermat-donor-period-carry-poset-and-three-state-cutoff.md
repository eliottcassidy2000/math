# Donor transport reads the directed period, then a poset of carries

Extend the [sharp tournament alphabet theorem](https://github.com/eliottcassidy2000/absolute-shtuka/blob/a00c235ef1b637168d721156d0eb135c4b2ef102/sources/bombieri-lang-strong-donor-sharp-alphabet-span.md) to a finite strongly connected digraph with at least two vertices. Let B≥3. Write g for the gcd of all directed cycle lengths. We allow arbitrary integer labels from a fixed translated interval of span L. After translating and rescaling the scalar, the equation is
```
x_v = B x_u - ε_uv,     ε_uv ∈ {0,...,L}.
```
For original z_v=B(z_u+ε_uv), with lower label m, take x_v=−z_v/B−m/(B−1), and subtract m from the labels.

## The exact denominator and the first two thresholds

A return around a directed cycle bounds its scalar between 0 and L/(B−1), hence this interval holds everywhere by strong connectivity. The fractional part advances by multiplication by B. At a fixed root, return lengths have gcd g: the root walks decompose into cycles, and a path from the root to any cycle and back gives two root walks whose length difference is that cycle's length. Since gcd(B^r−1,B^s−1)=B^gcd(r,s)−1, each fractional part lies in (1/(B^g−1))ℤ/ℤ. Conversely root fraction a/(B^g−1) propagates consistently, because the length modulo g of a path from the root to a vertex is independent of the path. The vertices so partition into g cyclic classes, and arrows go one class forward. Taking all propagated fractions in [0,1) and assigning their ordinary base-B digits gives an actual solution at L=B−1. Thus the bound B^g−1 on reduced denominators is exact, including denominator one at g=1.

If 0≤L≤B−1, a non-endpoint solution lies in [0,1) and is constant in each cyclic class. The only exception to using the fractional representatives is the constant endpoint x=1 at L=B−1: if one vertex is 1, each outgoing neighbor is at least 1, hence equals 1. More directly, for each word (d_0,...,d_{g−1}) in {0,...,L}^g, assigning x_r to the repeated base-B fractional expansion 0.overline(d_r...d_{r+g−1}) yields a solution, including the all-(B−1) word at the endpoint. The recurrence recovers every digit, so there are exactly (L+1)^g marked scalar assignments. A periodic graph (g>1) first permits a nonconstant assignment at L=1.

## Exact carry poset at the next threshold

For B≤L≤2B−3 the interval has width <2. For a fixed fractional orbit write x_v=f_r+h_v for v in phase r, with h_v∈{0,1}. Pin h_v=0 if f_r+1 exceeds L/(B−1). Put d_r=floor(B f_r). The label on u→v is exactly d_r+B h_u−h_v. Hence the complete feasibility rules, in addition to the interval pins, are
```
d_r = 0                 h_v ≤ h_u
1 ≤ d_r ≤ L−B           no constraint
d_r = L−B+1             h_u ≤ h_v
d_r ≥ L−B+2             h_u = 0.
```
This follows by checking the four ordered pairs of bits. Quotient the implications by strongly connected components and propagate the zero pins backwards along implications. The remaining choices are all upper sets of the resulting partial order (equivalently ideals in its dual). No choices are lost, since every permitted bit assignment reconstructs exact integer labels.

At L=B and g=1, f=k/(B−1). For k≥2 every vertex is pinned; for k=0 or 1 all arcs impose the same implication direction, so strong connectivity forces a single common bit. At L=B+1, x_v=1/(B−1)+h_v allows *every* bit assignment: labels are 1+B h_u−h_v, all in [0,B+1]. Thus B+1 is the exact first nonconstant span for every aperiodic strongly connected digraph, not only tournaments. A strongly connected tournament with at least four vertices has period one because a transitive triangle has a one-step and a two-step path between the same endpoints.

At g>1, use the phase word with one digit 1 and all other digits 0. The largest fractional part is B^(g−1)/(B^g−1)≤1/(B−1), so every upper lift is available at L=B. Implication arrows now follow one edge of the phase cycle forward and all the other edges backward. This is acyclic for g≥3; for g=2 both implication types go in the same direction between classes. Distinct vertices in the same class are incomparable. Therefore an arbitrary subset of *any specified cyclic class* can be put on the upper lift, by taking its upward closure. If some cyclic class has more than one vertex, the first span that can split vertices within a class is exactly B. For a concrete oriented witness, take three A_i and three B_i, orient A_i→B_i and B_i→A_j for j≠i. It is strongly connected with directed cycles of lengths four and six, so has period two. The chosen word makes the poset a complete comparison between the two shores, giving 2³+2³−1=15 lifts over the very same fractional orbit.

## Three different states in a tournament

For any strongly connected full tournament of at least four vertices, the exact minimum span to realize three scalar values is **2B+1**. At period one all scalar differences are integers in the normalized x coordinate. Translate their minimum to zero and call the width d. If there is an arrow from minimum to maximum, its label is −d, while some arrow leaves the maximum group for a lower state, with label at least (B−1)d+1. Otherwise any maximum-to-minimum arrow has label Bd, and some arrow leaves the minimum group for a larger state with label at most −1. Either way the span is at least Bd+1, and d≥2 for three values. To attain it pick an arrow u→v, assign x_u=0, x_v=2 and all others x=1. The extreme labels are −2 and 2B−1 because v cannot point back to u and has some outgoing neighbor. Translating the label interval preserves its span.

This is an affine-chart theorem. The directed clock, integral carry and alphabet bounds do not establish the original Lean coefficient gate at the larger spans or any absolute-shtuka descent statement.
