# When the conductor read descends through global cubic units

Combine [the equivariant conductor quotient](euler-hodge-scaled-conductor-cyclic-galois-module.md) and [the one-unit Picard formula](gauss-hodge-cyclic-cubic-picard-one-unit-regulator-depth.md). In the cyclic cubic case of different exponent four, let D=Z₃[ζ₃], δ=ζ₃−1, and K the trace-zero rank-one D-lattice. Fix compatible guards 1≤e≤s≤2e, write t=s−e, and let k be the δ-depth of a generator of the global norm-one units. Restrict attention to the **norm-one component** of the local relative units.

There is a natural equivariant read on that component: take its local logarithm and multiply by 3^e, then reduce in the square-zero conductor ideal. This is well-defined and onto. The commutative diagram on the trace-zero part is just the two reductions from K/δ^(2e)K:
```
conductor difference : K/δ^h K,  h=max(0,2t−1)
global Picard defect : K/δ^g K,  g=min(k,2e).
```
Thus the conductor read factors through the global Picard quotient **if and only if k≥h**. Conversely, the trace-zero Picard read factors through the conductor difference **if and only if g≤h**. For all thicknesses the simultaneous output attainable by one relative unit is the fiber product over K/δ^min(g,h)K, not the independent product of the two outputs. Its index in the independent product is 3^min(g,h). Its kernel on K/δ^(2e)K has order 3^(2e−max(g,h)).

Proof. The logarithm identifies local norm-one principal units with K. Multiplying a logarithm by 3^e puts it into the cubic-only conductor difference; the kernel after that multiplication is precisely δ^h K by the conductor intersection calculation. Since h≤2e, this kills the local guard and gives the asserted map. The global units contribute δ^k K by the one-unit formula. Containment of two powers of the same uniformizer gives the two factorization criteria. For simultaneous output select a representative of the longer residue class; it realizes the shorter residue exactly when the reductions to the shorter modulus agree. This proves the fiber-product and kernel claims without choosing a basis. The scalar norm factor is deliberately excluded, since its quotient is a different read.

At maximal thickness s=2e, the conductor reads the first 2e−1 digits. If global k≥2e, the trace-zero Picard read retains one more digit. If k<2e−1, the conductor instead retains strictly more. For conductor nine (k=0), the trace-zero Picard coordinate vanishes even when the conductor still reads several digits. This compares marked finite coefficient-order invariants, not geometric cycle classes.
