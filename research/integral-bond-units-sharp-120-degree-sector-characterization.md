# Sharp sector threshold for integral bond units

[Euler's total-real triangle obstruction](https://github.com/eliottcassidy2000/math/blob/5b000560f6ebf5c960d96d058b4d96b94ea32a05/research/integral-bond-charges-total-positivity-tree-obstruction.md) has a sharp complex-angle extension. Let G be a connected simple graph with a marked root. A balanced algebraic-integral charge is a sector charge of aperture θ if every root-free bond sum is a unit and, for every embedding of the number field into C, all these unit images lie in one closed angular sector of width θ. The sector can depend on the embedding.

- At aperture strictly below 120°, such charges exist exactly for trees.
- At aperture 120°, such charges exist exactly when every block is an edge or a triangle, equivalently when there is no simple cycle of length at least four. Quadratic Eisenstein integers suffice.
- At that threshold, a graph with any cycle cannot use a field with a real embedding. The construction is not a replacement for the distinguished positive real place in the previous specialization theorem.

## Norm rigidity at 120°

If u,v,u+v are three of the allowed bond units, then at each embedding their first two images have angular difference φ with |φ|≤120°. Hence
```
|u+v|²/(|u||v|) = |u|/|v| + |v|/|u| + 2 cos φ ≥ 1.
```
The product over embeddings is exactly one by the unit norm condition. Equality is forced everywhere: equal moduli and angle exactly ±120°. Thus v/u is a primitive cube root of unity. If the aperture is smaller, even one such additive triangle is impossible. Contract three nonempty arcs on any graph cycle, growing them into connected parts that cover the vertices by attachment along a rooted forest. The two parts away from the root and their union are all bonds, giving the required triangle.

## A four-cycle defeats the equality case

Similarly contract four nonempty arcs of any cycle of length ≥4 into connected parts covering the graph. Among the three consecutive parts away from the root let their charges be u,v,w. Every contiguous subunion is a bond; extra edges in the quotient do not spoil the connected shores. The pairs (u,v) and (v,w) therefore force v/u and w/v to be primitive cube roots. There are two cases. If the ratios agree, u+v+w=0. If the ratios are inverse, w=u and |u+v+w|=√3|u| at every embedding. In the latter case its absolute norm is 3^([K:Q]/2)>1. Either case contradicts the unit required by the three-part union.

## Construction at equality

In a connected graph without long cycles, each nonbridge edge is in a triangle, distinct triangles share at most one vertex, and the block-cut tree consists of edge and triangle blocks. Root this tree from the marked vertex. On an edge block give the child +1 and its parent −1. On a triangle give its two child vertices 1 and ζ, where ζ=exp(2πi/3); give its local root −1−ζ. Add contributions at shared vertices. Each local charge is balanced. A bond splits exactly one block, since an articulation between two split blocks would disconnect one shore. All other block contributions sum to zero on the shore, and the local root lies on the global-root side. Therefore every root-free bond sum is 1, ζ, or 1+ζ, all units in Z[ζ]. They occupy angles 0°, 120°, and 60°; the conjugate embedding uses the reflected sector. On trees the same edge construction works in aperture zero.

This classifies the exact boundary between cyclic finite-place tests and narrow simultaneous angular control. It proves no global Frobenius descent.
