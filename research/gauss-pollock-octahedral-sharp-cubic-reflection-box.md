# Sharp solid-symmetry enlargement of the seven-octahedral chart

Take O(j)=(2j³+j)/3. Following the [archived dyadic three-pair chart](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/pollock_octa_dyadic_actual_short_interval_density_20261210.md), use the three symmetric pairs of indices a±x,a±y,a±z and one singleton c. Their total is
```
6O(a)+O(c)+4aQ,       Q=x²+y²+z².
```
The archived proof used Q≤(a−1)² to keep all six paired indices positive. Here the *centered solid reflection* increases that range **sharply for two ternary classes**:
```
Q mod 3          0                  1                 2
safe Q bound     (6/5)(a−1)²        (a−1)²           (11/9)(a−1)²
```
The hypothesis is simply that Q is a sum of three squares. No density or asymptotic assertion about primes is required. These factors are sharp as uniform multiplicative box factors, not mere volume relaxations.

## The rational cube/body-diagonal reflection, with its integrality mark

Use the Euclidean reflection R(v)=v−(2/3)(x+y+z)(1,1,1). It preserves Q, and sends an integer vector to an integer vector if 3 divides the sum. Sign changes and coordinate permutations preserve Q as well. This keeps both the signed cube mark and the extra residue condition, rather than equating preservation of a mod-2 lattice with an isometry. The body diagonal is the one selected by the [cubic sum-plane/diagonal discussion](https://github.com/eliottcassidy2000/math/commit/b6013e2525acfbea48636f01452d4f098303c6b2).

For Q≡0 mod 3, the coordinates are either all zero mod 3 or all nonzero. Choose signs to make their sum zero mod 3. Let x≥0 be the largest absolute coordinate (permute and if needed negate all three), and put r=(y²+z²)^(1/2). In units where Q=1, if x≤√(5/6) the bound is already true. Otherwise the x-coordinate of R has absolute value at most (x+2√2 r)/3 and each other coordinate at most (2x+√5 r)/3. For x≥δ=√(5/6), both expressions are decreasing in x with r=√(1−x²), and at x=δ both are at most δ. This proves max |x_i|²≤(5/6)Q.

For Q≡2 mod 3, exactly two coordinates are nonzero modulo 3. Choose signs to cancel them. Write A,B for the magnitudes of the other two coordinates besides the largest x (so A²+B²=r²). As before the first coordinate after reflection is bounded by (x+2√2 r)/3. For the other two:
- If the largest coordinate is nonzero mod 3, the sign of the other nonzero coordinate is forced but the third is free. Choose the two smaller signs alike. If both are positive, their reflected coordinates have magnitude at most (2x+2r)/3, since the numerator has form −2x + A−2B or −2x−2A+B. If both are negative, magnitudes are at most (2x+r)/3: the numerators are nonpositive and their deficits are at most 2x+max(A,B).
- If the largest coordinate is zero mod 3, the two others can either be taken both negative (same bound), or of opposite sign. In the latter case make the larger of the two negative, writing the pair as (−A,B) with A≥B. The largest possible magnitude of the two reflected coordinates is at most (2x+A+2B)/3. Here A+2B≤(3/√2)r, by maximizing on A≥B≥0 with fixed r.

Thus both remaining coordinates are bounded by (2x+(3/√2)r)/3. Use δ=3/√11; if x exceeds δ√Q, all the bounds decrease in x and at δ√Q are at most δ√Q. This proves max |x_i|²≤(9/11)Q. The mod-1 row uses the original ball.

Sharpness: Q=30 needs largest coordinate 5 (with maximum 4 the remainder after 16 cannot be two squares, and maximum 3 is too small). Q=11 needs 3 (three squares taken from {0,1,4} cannot sum to 11). Q=1 needs 1. All three are themselves represented. Multiplication by powers of 4 preserves the extremal ratios because any three-square representation of a multiple of 4 is even in every coordinate. These witnesses make any larger uniform factors fail at arbitrarily large scales: take a−1 one below the required largest coordinate after scaling.

## Actual seven-term improvement and its limit

For fixed center a and fixed singleton c and Y=(a−1)², the number of legal Q in this enlarged chart is (77/81)Y+O(log(2+Y)), instead of (5/6)Y+O(log(2+Y)). Use Legendre's three-square criterion separately in the three residue classes: the excluded 4^e(8t+7) have density 1/6 in each class, since 3 is odd and coprime to their progression modulus. The sum of the three interval-length factors divided by three is 154/135, giving the relative increase 19/135. Each Q produces a distinct **actual integer** with seven positive terms, not a modular stand-in. The even and odd quadratic axes and the singleton remain separately named. For dyadic a, the old singleton residue injection still works because the maximum widened window 4a·(11/9)(a−1)² is smaller than O(4a), the minimum spacing between singleton values with the same residue.

The enlarged box does not guarantee a usable pair center and singleton for an arbitrary target. It also does not remove Legendre's forbidden Q, or the [singleton image holes on odd center axes](https://github.com/eliottcassidy2000/math/commit/cdc6061ea3327137debcb4ae8cfdc1f9c9b9b00c). Brady proves eventual coverage by a separate method ([paper](https://doi.org/10.1112/jlms/jdv061)); the universal seven-octahedron conjecture is not claimed here.
