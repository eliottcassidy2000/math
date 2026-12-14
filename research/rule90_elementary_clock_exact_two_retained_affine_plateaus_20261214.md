# The two retained affine plateaus have different second digits

Start with [Hardy's exact single-seed affine plateau](https://github.com/eliottcassidy2000/math/blob/6910209f31969b9673b249d77f8ea3440bb138b2/research/hardy_rule90_elementary_binary_exact_affine_retained_plateau_20261214.md), [the retained-digit atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/2df18bec38b162ea907a025a5c97d27dcb8c2512/abstract-concepts/rule90-elementary-clock-retained-code.md), and [the exact 16-slot retained codes](https://github.com/eliottcassidy2000/math/blob/3135744b2adb955f2b33dfe37ca5bd8b51a7c0c1/research/rule90_sixteen_clock_retained_codes_grassmann_distance_spectra_20261214.md). The first visible bit alone cannot distinguish the two affine plateaus. Two bits distinguish them by exactly two patterns.

For G=(C₂)^k over ordinary 2-adic coefficients, k≥5, normalize a zero-augmentation representative U so its augmentation is exactly zero. A primitive U with U²≡0 at precision r=2k−4 or 2k−3 always reduces modulo 4 to
```
             U(x) ≡ 1 + 2 f(x) mod 4
```
with f an affine Boolean function. At r=2k−4 **all** 2^(k+1) affine f occur. At r=2k−3 **exactly the two constant** f are excluded. This is more information than knowing that every primitive U reduces to the all-ones seed modulo two.

## Upper bound from two Walsh passes

Use the unnormalized ±1 Walsh transform. As in the sharp elementary theorem, the transform of U² at any character differs from its zero trivial value by a multiple of 2^(r+1). Consequently each transform coefficient of U is divisible by 2^(k−1) at both displayed precisions. Write it as 2^(k−1) a_χ, with a_0=0, and put b_χ=a_χ². Inverse Walsh gives
```
  U(x)= (1/2) Σ_χ a_χ (−1)^(χ·x),
  U²(x)=2^(k−2) Σ_χ b_χ (−1)^(χ·x),
```
where U² is convolution, not coordinate-wise squaring. The transform of b is divisible by 2^(k−2) or 2^(k−1) respectively. Summing b over any affine 3-flat in the first case, or affine 2-flat in the second, uses Fourier inversion with denominator 2^(k−3) or 2^(k−2), so the sum is even. It follows that a mod 2=b mod 2 has Boolean degree at most two or one respectively. Indeed these parity sums are the corresponding third or second Boolean finite derivatives, in particular along every choice of coordinate axes.

Expand parity χ·x as an integer polynomial modulo four. This gives
```
  U(x) ≡ (Σ a)/2 − Σ_i x_i Σ_χ a_χ χ_i
              + 2 Σ_(i<j) x_i x_j Σ_χ a_χ χ_iχ_j mod 4.
```
The linear sums are even and the quadratic sums are even, because over F₂ their summands have degree at most 3 and 4 respectively as functions of χ, less than k. Thus the low bit is constant (one by primitivity), and the second bit is affine.

At r=2k−3, if a mod 2 is zero, then a=2c and primitivity implies Σc is odd. The identity coefficient of U² is then 2^k Σc² of valuation exactly k, impossible. Since a_0=0, the only remaining affine parities are indicators of hyperplanes C={χ:χ·v=1}. The sum of b on C's complement is divisible by 2^(k−2), by using its Walsh values at 0 and v and dividing their sum by two. For k≥5 this implies 0≡Σ_(χ outside C) b_χ≡2Σ_(χ outside C) a_χ mod 8, where the last equality uses that each a_χ there is even. Thus Σ_(outside C) a_χ≡0 mod4. Meanwhile Σ a_χ≡2 mod4 because U(0) is odd. Hence U(0)−U(v)=Σ_(χ in C) a_χ≡2 mod4, ruling out a constant second bit.

## Exact witnesses

For any nontrivial character χ0 and affine hyperplane C not through 0 containing χ0, use a=1_C−2δ_(χ0). Then b=1_C, whose transform is divisible by 2^(k−1). The contribution of 1_C to U mod4 vanishes (its nonzero half-transform entries have size 2^(k−2)). Thus U mod4 is −(−1)^(χ0·x); negating also works. This reaches every nonconstant affine second bit at the later precision.

For the two missing constant patterns at r=2k−4, take disjoint dual codimension-two flats
```
  C₁={χ₁=1,χ₂=0},   C₂={χ₁=0,χ₃=1}.
```
Neither contains 0. Let a be one on their union, zero outside, and flip the signs at χ=e₁,e₁+e₃,e₃. These three characters sum to zero. Now b=1_(C₁ union C₂), whose Walsh transform is divisible by 2^(k−2). The half-transform of the two indicators vanishes modulo four because their nonzero entries have magnitude 2^(k−3), divisible by four for k≥5. The three flips contribute minus the sum of three ±1 characters with product one. That sum is 3 mod4 at every x, so U≡1 everywhere. Negation gives U≡3. All witnesses are integral because the Walsh sums of a have even parity, and their augmentation is zero since a_0=0.

## Complete final multi-digit plateau

Fix e≥2 and k≥6. At comparison depths r=2e+2k−8 and 2e+2k−7, the two visible depth strata have valuations e−1 and e−2. The former is exactly the affine one-bit image from Hardy. The latter is the exact two-bit image above: after dividing by 2^(e−2), it is all 1+2f at the earlier precision and the same with the two constants removed at the next. Earlier valuations cannot occur, by the sharp primitive stop 2k−3. Therefore the retained cardinalities at successive r starting at 2e+2k−8 are
```
    2^(k+2),   2^(k+2)−2,   2,   2,   1,   1, ...
```
At k=4 the second count still agrees (62); the first is 2304 because the one-bit branch there is the richer Pfaffian code, not the affine plateau. This is a marked local digit result. It does not give absolute shtuka descent or choose any live Gilbreath hot marks.
