# Sharp common-scale conductor in the fourteen-slot Pollock bank

The [five-family phase-complete fourteen-slot construction](https://github.com/eliottcassidy2000/math/blob/b0426b6ad63220abc90299f4f8e13f5a58959a11/research/pollock-fourteen-distinct-all-five-families-phase-completion.md) can hit a prescribed target and an arbitrary compatible residue on its physical scale at the same time. There is no ladder and no loss in the number of slots. In this chart the threshold is a sharp constant times the cube root of the target, with bounded error. This complements the [marked-scale radix headroom](https://github.com/eliottcassidy2000/absolute-shtuka/blob/8c4dc976dd3f52e69db30b60372b6d89aa71140c/sources/project-zeros-marked-scale-cubic-headroom-pollock-model.md), which concerns the scale on each rung of a different mechanism.

## The conductor

Let α=1,4,6,15,27 for tetrahedra, octahedra, cubes, icosahedra and dodecahedra. Keep exactly the parameter ranges of the fourteen-slot bank: H even, 1≤t≤H, h=0,…,8, j=0,1,2, and δ=0,1 with δ=0 sufficient for α odd. The free scale coordinate is k=H/2. For a prescribed sufficiently large target N, call P a complete marking modulus if *every* residue class modulo P contains an eligible k giving N in this bank. Then
```
P_max(N) = (23808^(-1/3)−23812^(-1/3)) (N/α)^(1/3)/2 + O(1).
```
The implied bounded error is uniform in N and in the finitely many family choices. For marks on H itself, use only residues compatible with H even; H≡r mod M then becomes a class modulo M/gcd(2,M) on k.

## Proof

In the parent chart the leading coefficient of C is
```
2·24³/6 + 12·20³/6 + 20·160 = 23808.
```
Its tetrahedral interval contains [C+9H²,C+d(H−16)²+149H²], so its lower and upper endpoints are 23808H³+O(H²) and 23812H³+O(H²). Conversely those same two cubic coefficients enclose the *entire* paired chart up to O(H²): the fine radius is O(H²), the moving contribution is nonnegative and bounded by (4H+5/2)H(H+1)=4H³+O(H²), and all terms caused by h,j,δ are lower order. The other families multiply both leading coefficients by α because their affine moment offsets are O(H²).

For each even H independently, the phase-completion theorem chooses bounded (h,j,δ) so that the affine progression has the prescribed residue of N modulo α. Crucially there is no need to lock H to a further progression: the phase selection is uniform for each H, with common O(H²) endpoint error. Put
```
lo=(N/(23812α))^(1/3)/2,   hi=(N/(23808α))^(1/3)/2.
```
For a sufficiently large absolute constant D, every integer k in [lo+D,hi−D] is eligible, and every eligible k lies in [lo−D,hi+D]. Indeed a fixed shift of H changes its endpoint cubic by Θ(H²), so choosing D large enough absorbs both quadratic endpoint errors. The inner consecutive block therefore hits every class modulo P up to its number of integers. Above the number of integers in the outer block not every residue can be hit, by counting. This proves the formula and its sharp leading constant. The index sum remains O(N^(1/3)).

This is a sharp modulus threshold for this specified fourteen-slot bank, not a restriction on other representations, arbitrary independent local scales, or a construction of an absolute shtuka.
