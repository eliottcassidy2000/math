# Exact translation-price optima for dihedral and quaternion groups

The [inverse-saturation theorem](https://github.com/eliottcassidy2000/math/blob/e00cd3efaa6efa1b2bcccba48ab723b2e209feaa/research/erdos-project11-all-cyclic-price-optima-inverse-saturation.md) reduces the translation-invariant compressed cactus model on a finite group G to a directed distance b with b(1)=0, b(g)+b(g⁻¹)=1 for g≠1, and b(gh)≤b(g)+b(h). The objective is the average of K^b over G: the average column gives an upper bound for any row weights, and uniform weights make every column attain it. Ordered multiplication matters in the constraints. Let M_G(K) be this optimum for K≥1. Two noncyclic cases have exact answers.

## Generalized dihedral groups

Suppose H is an index-two subgroup of G and every element of G outside H is an involution (in particular G may be generalized dihedral over an abelian H). Then
```
M_G(K) = [M_H(K)+√K]/2.
```
Saturation fixes each of the |H| outside values at 1/2, while the restriction is a saturated directed distance on H. Conversely extend any such distance on H by 1/2 outside. With both factors outside, the product lies inside and b(product)≤1. With exactly one outside factor, the product is outside and its price is at most the sum. The inside constraints are already satisfied. Thus there is no loss on restriction. For the ordinary dihedral group of order 2m this gives
```
M_D(K) = √K/2 + (1/(2m)) Σ_(j=0)^(m−1) K^(j/m).
```

## The quaternion group of order eight

Write z=−1, and b(i),b(j),b(k)=1/2+t_i,1/2+t_j,1/2+t_k. Their inverse values are 1/2−t_i, etc., and b(z)=1/2. The exact feasible region is
```
|t_i|, |t_j|, |t_k| ≤ 1/4,    |t_i|+|t_j|+|t_k| ≤ 1/2.
```
Squaring either sign of a quaternion unit gives z, proving the three individual bounds. To get the sum bound, choose the lower-price sign of each of two different units. The two orders of multiplication give opposite signs of the third unit, so the higher-price sign must still be bounded by the sum of the two lower prices. Conversely the sum condition suffices for every product involving two different unit axes. The individual bounds cover equal-axis products and multiplication by z: changing the sign changes the value by at most 1/2. This verifies all remaining triangles.

The objective increases with each |t| and is convex in their absolute values. Its maximum on the capped simplex occurs when the three magnitudes are 1/4,1/4,0 in some order (for K>1 these are precisely the maximizing magnitudes). Therefore
```
M_Q8(K) = [1 + 3√K + 2 K^(1/4) + 2 K^(3/4)]/8.
```
For the dihedral group of order eight the corresponding value is
```
M_D8(K) = [1 + 5√K + K^(1/4) + K^(3/4)]/8.
```
The quaternion value is strictly larger when K>1, by [K^(1/4)+K^(3/4)−2√K]/8. The groups have the same order and exponent, so neither invariant alone determines the translation-price optimum. The exact distinction combines the fixed-point budget of inversion and the order-sensitive triangle constraints. These are group-labeled price matrices in the finite cactus model, not a claim of integral descent.
