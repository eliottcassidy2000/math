# Moving a Pollock singleton costs a square-root height gap on the sharp Pell ray

The [sharp convexity height fence](https://github.com/eliottcassidy2000/math/blob/c6866d9f6ab388725e8f1d5557712e1ea8155756/research/pollock-pinned-cube-sharp-height-fence-and-unit-motion-cost.md) and [Shannon's fixed-total unit repair](https://github.com/eliottcassidy2000/math/blob/16cc5a42ee232b610388d19b2aa22ee5420da546/research/shannon-pollock-unit-singleton-repairs-pinned-cube.md) have a stronger separation than a one-unit radius penalty.

**Theorem.** Let (m,2h−1) run through the positive Pell solutions of m²−3(2h−1)²=−2, m≥5. Fix any nonzero integer d. For all sufficiently large roots on this ray, every positive five-term representation of m³ by F(x)=(x³−x)/6 with total index 5m, containing m+d, has radius H=max|x_i−m| at least h+c_d√m for some c_d>0. The other indices need not be distinct. In contrast the five distinct indices with offsets 0,±h,±(h−1) represent m³ exactly. This does not say that the shifted representation exists at larger radius. In particular the result applies to either locally prescribed unit sign, by choosing the smaller constant.

## Proof: chord deficit plus the marked cubic moment

Suppose there is a sequence of counterexamples with (H−h)/√m tending to zero, or with H<h. First the basic convex box bound (without distinctness) gives H²≥(m²+5)/12=h²−h+1/2: by majorization the extrema of the five-index box at total 5m have offsets (−H,−H,0,H,H). Since H is an integer, this implies H≥h. Put r=H−h, and suppose r=o(√m); in particular H∼m/√12.

For u an offset of one of the four other indices let ℓ(u) be the chord interpolating F(m−H) and F(m+H). Exactly
```
 ℓ(u)−F(m+u)=(H²−u²)(3m+u)/6.
```
The sum of the four offsets is −d. Therefore the sum of their chord deficits is exactly
```
 2mH² + md²/2 + (d³−dH²)/6 − m(m²+5)/6.
```
Since m²+5=12h²−12h+6, this is O_d(mH(r+1)). Each individual deficit is at least (H−|u|)H(3m−H)/6. Hence the sum s of the four nonnegative endpoint distances e_i=H−|u_i| is O_d(r+1). All four offsets are near endpoints, and their bounded total forces two on each side. Number the positive side first. Then the signed sum of the e_i is d.

Let q=Σ e_i², q_s=Σ sign(u_i)e_i², t=Σ sign(u_i)e_i³. The sum of squares of all five offsets is 4H²−2Hs+q+d², and the sum of cubes is −3dH²+3Hq_s−t+d³. Expanding the target and substituting the Pell equation gives the exact identity
```
 m[(24r+12−6s)H + 3q+3d²−12r²−12r−6]
   = 3dH² − 3q_s H + t − d³.
```
Divide by H². The terms apart from the leading ones are O_d((r+1)²/H)+O_d((r+1)³/H²)=o(1). Thus
```
 (m/H)·6(4r+2−s) = 3d + o(1).
```
The expression in parentheses is an integer, while m/H→√12. Boundedness makes that integer constant on a subsequence; no multiple of 6√12 can equal the nonzero integer 3d. Contradiction. This proves the claimed square-root separation. The contradiction is archimedean plus an integral endpoint count, not a missing local residue.

## Relation to the simultaneous proof tracks

- [Hadamard's prime-root opposite-pair rigidity](https://github.com/eliottcassidy2000/math/blob/48589d92f9b7cb607848556f7c45b26925d12dc5/research/hadamard-pollock-centered-prime-cube-symmetry-rigidity.md) uses a modular collapse and exact convexity. Here primality is unnecessary and the obstruction is to *all* representations with the chosen shift and a small radius, even unpaired ones.
- [The signed FCC Pollock/Pell ray](https://github.com/eliottcassidy2000/math/blob/7ce381bf4831b4dda40b1eade1950582823004b4/research/hadamard-pollock-nonpaired-pell-fcc-outside-affine-atlas.md) goes in the other direction: examples where a cubic interaction is forced. It is not the paired equality ray studied here.
- In the [marked gluing atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) the retained datum is an integral comparison in the same frame. Here retaining both the total endpoint-distance count and the signed singleton shift is decisive; comparing only smooth radii misses the irrational leading mismatch.
