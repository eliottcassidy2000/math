# The Gaussian determinant's second aperture and its four-branch excess

[Shannon's first determinant aperture](https://github.com/eliottcassidy2000/absolute-shtuka/blob/12e75726b20d39ded0d39be2e8b8fa91325c88a3/sources/two-anchor-gaussian-first-determinant-improvement-aperture.md) prices the next 5-adic rung as a competitor to the shortest frame. Continue the cap up to C<√(13/5). The next genuine competitor is a primitive **norm-eight** Gaussian cofactor. There is a new sharp threshold
$$
 C_8=\sqrt2\cos\!\left(\tfrac12\arctan(1/8)\right)=1.411480739\ldots .
$$
At √2≤C<√(13/5) the probability of some strict improvement over a shortest frame's determinant is 0.1303750395… for a single branch, rather than 0.05120819… from the norm-five competitor alone. In [Hadamard's four common 1105 branches](https://github.com/eliottcassidy2000/absolute-shtuka/blob/e3e00c0b53baeb00ebaac2bfecd2080726837b30/sources/gaussian-1105-four-branch-fourth-order-height-law.md), the chance of strict improvements simultaneously in all four is about 0.000896795, not the independent value 0.000288920.

## Second aperture at the same marks and anchors

Write Δ=A+iB for the shortest Gaussian generator, rotated so A is odd and B even, R=|Δ|. This works at the single 5-adic mark and at a common frame with the extra split places 13 and 17. Any frame of height ≤CR has Gaussian cofactor of norm ≤5C². For C<√(13/5) the complete possible positive norm list is 1,2,4,5,8,9,10, by sums of two squares below 13. Norm 1 gives the reference. Norms 2 and 10 have odd-odd cofactor coordinates, giving odd imaginary part and hence no integral denominator. Norm 4 doubles a unit and either is imprimitive or has determinant four times the reference, as in the first aperture argument. Norm 9 is three times a unit; the nonswapped orientations are imprimitive and the swapped orientations have odd imaginary part. Norm 5 is allowed only on the chosen 5 branch and, after the parity rotation, is precisely the next-rung competitor. None of the extra marked places divides these eligible cofactors.

The new cofactors are unit multiples of 2(1+i). The absolute values of the resulting real and imaginary parts are 2|A−B| and 2|A+B|, in either order. Both orientations give admissible primitive frames: A±B are coprime odd integers because gcd(A,B)=1, so after halving the imaginary coefficient the two diagonal entries remain coprime. A norm-eight cofactor is also a unit at all marked odd primes here. Its determinant is 2|A²−B²| regardless of orientation. Rotate so that the smaller entry in absolute value lies on the real axis: for |Δ|=R and δ the angular distance to the nearest diagonal, the least possible height of the two orientations is
$$
\sqrt2\,R\max(2\sin\delta,\cos\delta).
$$
Compared with the shortest frame determinant |AB|/2, strict improvement is exactly |tan(2δ)|<1/8. In that interval cosδ dominates 2sinδ, so improvement under the cap occurs iff
$$
\delta_8(C)\le\delta<\alpha_8,\qquad
\alpha_8=\tfrac12\arctan(1/8),\quad
\delta_8(C)=
\begin{cases}\arccos(C/\sqrt2)&C<\sqrt2,\\0&C\ge\sqrt2.\end{cases}
$$
Below C8 the interval is empty; equality at C8 does not allow strict improvement. Its angular density is [4(α8−δ8(C))/π]_+, with zero understood below C8.

The norm-five and norm-eight improvement events are disjoint even without a cap. Indeed norm-eight improvement implies |cos(2θ)|<1/√65 and |sin(2θ)|>8/√65 for θ=arg Δ. With φ=arg(i(2−i)), this gives |sin(2(θ+φ))|>4/√65>1/5, whereas a norm-five improvement requires |sin(2(θ+φ))|<1/5. Consequently the total single-branch density simply adds Shannon's norm-five density (constant once C≥√5/2) and the displayed norm-eight density. The exact saturated value in the indicated cap interval is
$$
q=\frac{\arctan(2/11)+\arctan(1/7)}{2\pi}
 +\frac{2\arctan(1/8)}{\pi}.
$$
No assertion is made beyond the next possible cofactor norm, 13.

## Four branches: exact excess for the improvement event

Normalize angles modulo π to the unit circle. Let f be the indicator of the union of angular improvement intervals for a fixed cap. In Hadamard's four-branch model any three angles are Haar-independent, and θ₁+θ₄=θ₂+θ₃ on the circle. For K the number of improving branches, write q=∫f and δ=∫(f*f)^2−q⁴. Then the *whole* count law is
$$
\mathbb E z^K=(1-q+qz)^4+\delta(z-1)^4,\qquad
\delta=\sum_{n\ne0}|\widehat f(n)|^4>0
$$
whenever the event has positive measure strictly below one. The first equality expands the product of (1+(z−1)f) over the four branches and uses three-wise independence; the second is Parseval applied to the convolution. This retains the four-way dependence of the actual improvement event, not just that of a common height cutoff.

For √2≤C<√(13/5) the event consists of three intervals modulo π: one at center arctan(1/2) with left width (1/2)arctan(1/7) and right width (1/2)arctan(2/11), and two centered at π/4 and 3π/4 of halfwidth α8. The all-four probability above is the exact convolution integral for this three-interval set. To replay the decimal, divide the endpoints by π; for every choice of four intervals reflect the middle two, and sum their real convolution at integer points k. If the resulting four intervals are [a_j,b_j], their ordinary convolution at k is (1/6) Σ_{e∈{0,1}⁴}(−1)^|e|(k−Σ_j(a_j+(b_j−a_j)e_j))_+³. Only finitely many k lie in the overall support. This is also a finite expression in the named angles without Fourier truncation.

## Archive transfers

* [Ramanujan–Pell trace norm obstructions](https://github.com/eliottcassidy2000/math/commit/a478167954759badf92167c6d928bd6935206fb2) use exact split norms to exclude proposals before measuring real size. Here small norm plus parity reduces the candidates to a literal finite list.
* [Marked totient replica collisions](https://github.com/eliottcassidy2000/math/commit/cbee20afc207294061f2ca41f247aef5ae643ee3) retain angular \(L^k\) information beyond a scalar law; the Fourier fourth-power sum is the extra datum after three independent reads.
* [Petersen boundary isosceles correspondence](https://github.com/eliottcassidy2000/math/commit/3d5adf7869e3d5d4d2b6bfcd61fb29f48fd68ec9) uses equal boundary masses and their difference as distinct reads. Here the sum controls the shortest orientation of the new frame, while the difference is what makes its determinant small.

All frames keep the same anchors and the same local Gaussian target at each rung. This is an exact fixed-frame aperture and branch law, not an unrestricted shtuka height estimate.
