# The Pell carry clock has an exact spectral law in every odd base

[Euler's marked carry calculation](./euler_fixed_label_frobenius_repair_pell_and_nonsplitting_20261212.md) gives Pell agreement growth at base 3. The Perron rate in **every odd base** p≥3 is the explicit value
```
lambda_p = 1/(2 sin t_p),
tan(pi/4 + p t_p/2) = 2 cos t_p,   0 < t_p < pi/(2p).
```
The root is unique. In particular the normalized survival rate lambda_p/p decreases strictly to 1/[4 arctan(1/3)] = 0.776999… . Base 3 has lambda_3=1+sqrt(2), so its rate is 0.804738… . The count statement does not require a field; the carry-cycle implications below use the odd prime base as in Euler.

## Agreement as a band matrix

Write p=2m+1. A depth-r input agrees exactly when no carry occurs before the final column. With boundary digit e and free last digit, the number of fixed sites is f_r(e)=p (A^(r−1) 1)_e, where A indexes balanced digits and A_(i,j)=1 exactly when |i+j|≤m. Let B be the simple band matrix B_(i,j)=1 for |i−j|≤m, and J the reversal permutation. Then A=BJ, BJ=JB, and J1=1, so
```
f_r(e) = p (B^(r−1) 1)_e.
```
This changes the sum constraint into a difference constraint while retaining the fixed boundary digit. The matrix B is nonnegative, connected, and has positive diagonal, so its positive eigenvector determines the growth for every e.

## Solve the positive eigenvector

Index the rows 0,...,2m, reflect about m, and on the first half set
```
v_i=sin(phi+2 i t),
phi=pi/4−(m−1/2)t,    i=0,...,m.
```
For 0<t<pi/(2p) this vector is positive on the half and after reflection. The difference between two successive band rows on the first half is exactly the entry v_(m−i−1) for rows i and i+1. Using the sine difference identity, the candidate satisfies
```
lambda (v_(i+1)−v_i)=v_(m−i−1),
lambda=1/(2 sin t).
```
Hence the residual Bv−lambda v is constant. The middle row is twice the sum of the first row minus v_m. Therefore the residual vanishes exactly when (lambda+1)v_m=2lambda v_0. Put X=pi/4+pt/2, so v_m=sin X and v_0=cos(X−t). The boundary equation becomes (1+2 sin t)sin X=2cos(X−t); its sine terms cancel, leaving tan X=2 cos t. The left side increases from 1 to infinity while the right decreases from 2, giving the unique root and Perron eigenvalue.

In the reversal-even order-two quotient at p=3 the eigenvalue solves lambda²−2lambda−1=0, recovering the Pell rate. For general p let alpha=2 arctan(1/3). Putting u=p t_p gives tan(pi/4+u/2)=2cos(u/p), so u increases to alpha. Also p sin(u/p) increases for fixed u>0 as p increases. These two monotonicities prove the strict decrease of the normalized rate. One expansion of the boundary equation gives
```
lambda_p/p = 1/(2 alpha) + (1/5 + alpha/12)/p² + O(p^−4).
```

## Uniform depth bounds and the rank/edit gap

The eigenvector is increasing from the edge to the center and max(v)/min(v)=2lambda/(lambda+1)<2. Comparing the constant vector above and below with v yields the all-depth estimates
```
(1/2)(lambda_p/p)^(r−1) ≤ f_r(e)/p^r ≤ 2(lambda_p/p)^(r−1).
```
Moreover the fixed count is largest for e=0 and smallest for |e|=m at each depth r≥2: for each positive symmetric input, successive band rows add a positive entry toward the center, and B preserves symmetry. Thus this rate controls the tail of the first carry for every boundary digit, with one pair of constants independent of p.

If C_r is the count of cycles in Euler's relative permutation at an odd prime, its nonsplitting theorem gives C_r=(1−1/p)sum_(j≤r) f_j + f_1/p. At fixed p the Perron asymptotic gives
```
C_r/f_r -> (1−1/p) lambda_p/(lambda_p−1).
```
Equivalently (marked Hamming distance minus marked matrix rank)/f_r tends to (p−lambda_p)/(p(lambda_p−1)). This separates the loss of agreement from the loss of cycle count at every prime, not just at the ternary size 27.

Three archive routes: [dyadic break-process transfer](https://github.com/eliottcassidy2000/math/commit/58b8699d899225233dcf9263b22f556001066ac3) suggested measuring survival rather than fitting a return clock; [the Collatz transfer on the Riemann sphere and Pell unit](https://github.com/eliottcassidy2000/math/commit/75688201c54f72d7da4aa352f4cbaa100a823fca) suggested the exact boundary angle; [Ferrers Fourier rectangles](https://github.com/eliottcassidy2000/math/commit/c0e69970769b13eb9b053b44d93c2ed17cee93a5) suggested replacing rows by successive differences rather than discarding the edge of the band.
