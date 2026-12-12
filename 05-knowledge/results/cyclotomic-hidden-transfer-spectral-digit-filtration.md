# Every hidden digit at every power of a mixed cyclotomic seam

Use cyclic orbit levels a (length p^a) and unscaled cyclotomic sheets at precision p^k. Let K be the hidden ideal and let L be the occupied positive levels. [Shannon's lifetime criterion](https://github.com/eliottcassidy2000/math/blob/3ea6e8cc6a50e0b41292485e6b54cd41e49f6855/05-knowledge/results/shannon_mixed_cyclotomic_sheet_nilpotence_20261212.md) gives exactly when K^j vanishes. Here is the full module of surviving digits in every source–target block, extending the [precision-one block formula](https://github.com/eliottcassidy2000/math/blob/375e91d353fed2e0d136c7753ef8a8fe71ec9540/05-knowledge/results/cyclotomic-sheet-hidden-ideal-mixed-orbit-powers.md).

For a chosen source orbit a, target orbit b, and power j≥1, use the norm coordinates in R_b=Z[x]/(x^(p^b)−1). At cutoff d, the coordinate consists of φ(p^d) coefficients of the remainder at that cutoff, multiplied by the norm N_(d,b)=(x^(p^b)−1)/(x^(p^d)−1). Put φ(p^0)=1. For d≤min(a,b), define
```
w_d = min over d<b₁<⋯<bⱼ=b, b_i∈L of  Σ_i [k−(b_i−b_(i−1))]_+,  with b₀=d.
```
An empty minimum, or d>a, means w_d=k after clipping to k. Then the image-of-1 coordinates of the (b,a) block of K^j are exactly
```
⊕_(d=0)^b p^min(k,w_d) (Z/p^k)^(φ(p^d)).
```
In particular the exact number of surviving base-p digits is Σ_d φ(p^d)·max(0,k−w_d). This is for each marked pair of individual orbits, so multiplicities repeat the coordinate counts.

For the full ladder of occupied positive levels through b the formula simplifies to
```
min(k,w_d) = min(k, [j k − (b−d)]_+)   for d≤a.
```
For example at p=2,k=2, source and target level 5: K² in a single block has six digits (two each at cutoffs 0, 1, and 2); K³ has one digit at cutoff zero; K⁴ vanishes. A lifetime alone does not give these counts.

## Proof: keep the lowest virtual cutoff fixed along a surviving path

A basic hidden map from a to b has polynomial image p^[k−b+h]_+ N_(h,b) f with 0≤h≤min(a,b), f reduced at level h. These span all hidden maps by the monic top-sheet division in [Littlewood's exact Smith calculation](https://github.com/eliottcassidy2000/math/blob/262056b5ced678ccc07267555b74cbb4fbbdb58c/05-knowledge/results/littlewood_prime_power_cyclotomic_seam_hidden_digits_20261212.md). Indeed an upward norm multiplies every shared-sheet value by p^(b−a), and the further successive cyclotomic divisions multiply to N_(h,b). Each generator is individually hidden, including the zero case h=b.

If a product to level i has image p^s N_(h,i) f, its hiddenness gives the cost condition s+i−h≥k for the generator paths under consideration. Compose with a generator to level l with cutoff H. Reducing the old norm at level H contributes p^(i−max(h,H)); the new norm cutoff is min(h,H). If H≤h, that cost alone kills the product, by s+i−h≥k. If H>h, the cutoff stays at h and the extra cost is exactly
```
[k−l+H]_+ + i−H ≥ [k−(l−i)]_+ .
```
In particular when l≤i it is at least k and the product dies. On a strict climb the bound is attained by H=i, which is strictly above h for any nonzero incoming generator. The cost condition is preserved: geometrically the new norm multiplied by p^s still vanishes on all sheets by the cost estimate, and explicitly the new valuation plus l−h is at least k. Thus a fixed first cutoff h is unchanged throughout a surviving route; its first cost is [k−b₁+h]_+ and every further best cost is [k−(b_i−b_(i−1))]_+.

For each path and fixed initial cutoff h, taking all these least-cost transfers creates the entire corresponding norm ideal at its target: the path realizes its generator, and composition on the target with an arbitrary polynomial in x produces all its polynomial coefficients. Conversely every product is a sum of generator paths and lies in the sum of these ideals. In the monic norm coordinates, a norm ideal of cutoff h contributes exactly the coordinates with cutoff d≤h; this follows from N_(h,b)N_(d,h)=N_(d,b) and recursive monic division. For a fixed coordinate d the optimal eligible first cutoff is h=d, since raising h cannot reduce its first cost and does not help with path feasibility. This is precisely the stated w_d.

Finally on the full ladder distribute b−d across j positive integer gaps. If there are not j available steps the clipped value is k. Otherwise the smallest total shortfall below k per gap is [jk−(b−d)]_+, by filling gaps up to k before assigning any surplus. This gives the simpler formula. All coordinates are integral and no coefficient read is divided by p; changing the normalization changes the ideal.
