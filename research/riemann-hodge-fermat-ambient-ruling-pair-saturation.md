# One binary gluing bit for the Fermat ruling and hyperplane pair

On the complex Fermat sextic let H=h^2, D=f*(alpha-beta) as in the [real-sphere computation](https://github.com/eliottcassidy2000/math/blob/4eb2b4e3993c4cc0ac947f5368f4db43710b047b/research/riemann-hodge-fermat-cube-ruling-integral-scale-real-sphere.md). In the free integral middle lattice L, the saturated span of H,D is exactly
```
Z H + Z ((H+D)/2).
```
The unsaturated diagonal pair has Gram diag(6,486), while the displayed basis has Gram [[6,3],[3,123]] and determinant 729. Its second generator is algebraic: it equals f*alpha - 4H, since f*(alpha+beta)=9H. Thus the entire saturated integral cohomology lattice in this two-dimensional rational plane is represented by integral algebraic cycles.

**Proof.** The relation just given exhibits an index-two enlargement. The determinant 6·486=54² allows saturation only at 2 and 3. Its 2-valuation is exactly two, so the enlargement has used the entire possible 2-primary index. There is no 3-primary index: evaluate an integral relation modulo 3 on the real sphere, where the two pairings are 0 and ±2, and on a standard plane, where they are 1 and ±9. The resulting matrix is invertible modulo 3 and remains so after the index-two basis change. This excludes every additional 3-denominator.

**Three different denominators.** Since D is primitive and L is unimodular, the orthogonal projection from L to Q D has image Z(D/486). From the hyperplane-primitive lattice H^perp the image is Z(D/243): the parity relation D≡H modulo 2 makes every pairing even, and the real sphere attains ±2. In contrast a named standard plane projects to ±D/54. None of these denominators describes the saturation of the eight original plane classes or of Zheng's determinant cycle, and this calculation on the Fermat fiber does not assert a result for the pinned characteristic-zero eight-plane sextic.