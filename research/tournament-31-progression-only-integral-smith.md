# The progression-only physical incidence lattice splits exactly by doubling clock

Complement the [legal-triangle Smith computation](https://github.com/eliottcassidy2000/math/blob/a9f72dee56f8a156217b3037735632f74e05d2dc/research/tournament-31-physical-legal-cut-lattice-exact-smith.md) by taking the other 465 columns, the arithmetic-progression triangles. In the [three doubling blocks](https://github.com/eliottcassidy2000/math/blob/3b0fc55758031006d7c9d43a1cbcbe422e5ab70c/research/tournament-31-progression-conflict-cayley-three-blocks.md), the unsigned pair incidence is a direct sum of three 155×155 matrices. Each block has cokernel

    (Z/2)^30 × Z/33.

Thus the full progression-only matrix has cokernel (Z/2)^90 × (Z/33)^3. Unlike the legal bank, its odd obstructions are at 3 and 11, and they are independent on each doubling clock. The result is about signed integer fillings, not independent sets or a mixed Steiner sheet.

## Eliminate four of the five layers integrally

On one block choose an oriented step d_k=2^k d_0, k modulo five. Use the midpoint e (in Z/31) to index pairs with difference ±d_k, and the midpoint s to index progression triangles of step d_k. Let t act by translation and work over R=Z[t]/(t^31−1). The row at step d_k has a long-pair contribution from x_(k−1) at the same midpoint, and short-pair contributions from x_k at midpoints shifted by ±d_k/2. Hence the block operator is

    (Bx)_k = x_(k−1) + c_k x_k,   c_k=t^(d_k/2)+t^(−d_k/2).

The four unit coefficients of x_(k−1) allow integral elimination; because the cycle length is odd, the remaining endomorphism is multiplication by 1+∏c_k. At t=1 the product is 32. At any other 31st root, use c_k=(t^d_k−t^−d_k)/(t^(d_k/2)−t^(−d_k/2)). The denominators are nonzero and the product telescopes to 1. These character evaluations determine the degree≤30 representative, giving ∏c_k=1+(1+t+⋯+t^30). Thus the operator left by elimination is 2I+J on the 31 midpoint coordinates, where J is the all-ones matrix.

## Recover the integral tests

The determinant of 2I+J is 2^30·33 (2 on the sum-zero subspace and 33 on constants). Modulo 2, the image consists precisely of constant vectors, giving 30 binary conditions. The sum of its output coordinates is 33 times the sum of its input coordinates, giving an independent condition mod 33. The joint map to the binary quotient and Z/33 is onto, by CRT, and its target order equals the determinant. Therefore a reduced demand is fillable exactly when all 31 entries have the same parity and their sum is zero modulo 33. Apply this independently after the elimination in each of the three clocks.

The all-ones physical demand fails: its only rational progression-only fill gives weight 1/3 to every physical triangle (each pair is in exactly three progressions, and the matrix is invertible). This does not prevent an integral fill after mixing legal triangles into the demand. It gives an explicit dual comparison: one reserve splits into topology/2 and odd 3,11 charges by doubling clock, whereas the other requires position-sensitive odd charges across the full bank.
