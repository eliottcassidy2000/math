# The repeated 3+1 split has a two-unit integer energy defect

Start with one triangular face of the [Golden Geodesic](https://zenodo.org/records/25079272). The *combinatorial* midpoint subdivision has three interchangeable corner children and one distinguished central child. Repeat it h times. Study integer charges invariant under an independent rotation of the three corner subtrees at every face (the rooted wreath action). This is a formal self-similar symmetry of the address tree, not a claim that the embedded geodesic admits all those rotations independently.

The leaves are grouped by their word of corner-versus-center choices. A word with k corner letters has orbit size 3^k; there are binom(h,k) such orbits. Let C be the fixed total charge, and write C=4^h q+r, 0≤r<4^h. The least possible sum of squared physical leaf charges, with the symmetry imposed, is exactly

    4^h q²+(2q+1)r + 2·1[r≡2 mod 3].

Without the symmetry the minimum is the first two terms. Therefore the integer cost of this particular fractal symmetry is **never more than two**, regardless of depth. The unique all-central leaf is the reason: its orbit is the only one not divisible by three.

## Proof

Write each orbit's integer charge as q+x. The excess over the unrestricted optimum is Σ_orbits 3^k x(x−1). Every term is nonnegative, and all terms vanish exactly if each x is 0 or 1. The constraint on total excess charge is Σ 3^k x=r.

The multiset of noncentral sizes divided by three has complete subset sums from zero through its total: it consists of 3^(k−1) appearing binom(h,k) times for k≥1. The first sizes are ones. At each next power the sum of earlier terms is at least that power minus one: for the first jump there are h ones, and at later jumps the immediately preceding power has multiplicity ≥3. The h≤2 endpoints verify the same rule directly. The greedy interval induction for bounded sums then gives every integer in the range.

If r≡0,1 mod 3, put that residue at the central leaf and make all other shifted values 0 or 1 using that subset-sum rule. If r≡2, the central shifted value must be ≡2 mod 3, so it alone contributes at least two. Put x=2 there; use other binary charges to total r−2. This meets the bound. Depth zero is immediate.

The same address model can be retained over an arbitrary abelian group without an energy: orbit values at one level project by parent = center + 3·corner. At 3-adic coefficients the parent digit modulo 3 is consequently forced at the central child. The energy statement is the stronger integer assertion that one distinguished orbit suffices to pay the exact obstruction.

## Local optima can be incompatible across refinement

At C=7 the depth-one optimal assignment has the central charge 1 and all three corner charges 2. At depth two the optimal energy is 7, so every leaf must be 0 or 1. But within an invariant child block the sum of four such values is 0, 1, 3 or 4, never 2. No depth-two optimizer refines the depth-one optimum. One depth-two optimum instead has center 4 and corners 1 when read back at depth one.

Thus a usable recursive state must keep the actual charge and the boundary requirement, not just the optimum value calculated at separate scales. This is the same mathematical distinction as [the named comparison maps in the overlap barcode](https://github.com/eliottcassidy2000/absolute-shtuka/blob/ce575dd92588a1f9838f28d677d2cc871844b231/research/project03-ragged-overlap-persistence-barcode.md), but it is a finite combinatorial example rather than arithmetic descent.

## Archive links

- [Recursive Petersen 5/3 weight rates](https://github.com/eliottcassidy2000/math/blob/c94ee0d9e106e6f3da72c87dd993953536fcdcca/research/golden-geodesic-recursive-petersen-register-minimum-lifts.md): the relay preserves a specified coarse word. Here the corresponding mark is the all-central address and its carried charge.
- [Two-grid geodesic seam](https://github.com/eliottcassidy2000/abstract-structures/blob/eb28defbcb43ce7a6b6a7ebe8771396d3154d227/abstract-concepts/golden-geodesic-two-grid-curvature-fractal-seam.md): summing fine charges is a linear gluing rule; the nonzero penalty here comes from forcing symmetry on the integer lifts.
- [Mac Lane–Neményi pressure monodromy](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/nemenyi-pentagon-global-pressure-and-scale-monodromy.md): different local optimizations can agree at a coarse rank while their marked lifts fail to compose.

The mechanism does not depend on the history-based interpretation of the preprint's geometric labels, on its actuator assumptions, or on physical continuous energies.
