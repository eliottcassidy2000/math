# Split-wheel density of the Pollock corner reflection

[Gauss's unrestricted count](https://github.com/eliottcassidy2000/math/blob/9bf5c99566e4b0b8004baa8b9bcdc9600da62e94/research/gauss-pollock-corner-first-height-alias.md#how-many-labels-does-the-reflection-identify) gives one persistent duplicate pair per 196 labels to leading order. Filter both labels and duplicate pairs by divisibility of the norm Q by a fixed product M of split prime powers. For every center residue modulo M the limiting ratio of surviving duplicate pairs to surviving labels is
```
1/196                              if e=v_7(M)=0,
(6e+1)/(28(6e+7))                 if e≥1.
```
Thus the mixed-91 wheel increases the loss to 1/52, and arbitrarily deep 7-power filtering raises the ratio toward 1/28. No other split prime changes this ratio, even at higher powers.

As in the original count, first take a large enough that unequal corner-affine functions with a fixed slope cutoff do not collide, then grow the cutoff. The assertion is uniform over the finitely many center residues. For a fixed modulus, lattice points in each class of a dilated polygon equal its area contribution plus O(B) for slope bound B; the parity class for ordinary labels and excluded equality lines do not change the relative frequencies at these odd moduli.

At p^k, ordinary labels u,v translated to x=a−u,y=3a−v produce a uniform pair modulo p^k. The map to x+sy,x−sy, s²=−3, is invertible for the split primes in question. The fraction whose product vanishes mod p^k is
```
S_p(k) = p^(-k)(1+k(1−1/p)),     S_p(0)=1.
```
For valuations i<k, the probabilities of v_p(first)=i and p^(k−i) dividing the second multiply to (1−1/p)p^(-k); the remaining term is p^(-k).

Use [Riemann's reflection coordinates](https://github.com/eliottcassidy2000/math/blob/8623528da86e177ef0ee7c4193bc722cc4e69932/research/riemann-pollock-corner-ray-collisions-prime-seven.md): arrange the two labels as (h,3h+14j) and (h+9j,3h+13j) for j>0. This gives one integral (h,j) per duplicate pair; admissibility and the slope cutoff determine a polygon minus a bounded collection of lines. For p≠7, the map (h,j)→(u,v) has determinant 14, a unit at every odd split prime besides 7, so its relative filtering factor is the same S_p(k). At 7 put H=a−h. Then
```
Q = H² + 3(3H−14j)² = 28 (H²−9Hj+21j²).
```
The quadratic in parentheses has two distinct linear factors modulo 7 (H and H−2j); they lift uniquely through every power of 7 and the two factor coordinates remain invertible. So the pair filter is S_7(e−1), while the label filter is S_7(e). CRT multiplies the factors. The final quotient is (1/196)S_7(e−1)/S_7(e), which yields the displayed formula.

The extra 7 is not a choice of threshold: the reflection coordinates themselves force one 7-adic valuation before the two independent split factors are read. Thus prime 7 both explains the real-height ambiguity and changes its frequency under local filtering. This counts corner-chart heights, not unrestricted Pollock targets.
