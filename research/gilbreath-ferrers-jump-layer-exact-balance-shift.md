# The exact jump-layer balance is shifted past the signed-tail midpoint

[Shannon's balance](https://github.com/eliottcassidy2000/abstract-structures/blob/f83a0b0d15db75bb992ac70298ab88e035f8758e/abstract-concepts/shannon-ferrers-secondary-phase-balance.md) is for the first signed digit-tail correction. In the strict regime in which that balance is at the midpoint, the **exact** correction is still positive there. Its unique nearby zero is later by order h^beta. The shift is caused by the new triangular area after the right-hand crossing, not by an imbalance in the two original active tails.

Fix an interior ternary jump v with q_+=Q(v+)/8 and q_-=Q(v-)/8 such that q_->q_+/2. Write t=3^-n, h=(3/8)^n, s=t(v-3hb), a=1/[2(1+2s)], B=q_+/a, and beta=log_3(8). Here a and B are evaluated at b, not frozen at their limits. Let C_h(b) be the exact scaled excess over the frozen clipped jump profile of [Hadamard](https://github.com/eliottcassidy2000/math/blob/91dbfff6eab6067359105dbe9f61750adb64f142/research/hadamard-ferrers-jump-layer-second-fractal-scale.md). Let b_0 solve b_0=B(b_0)/2. Thus b_0=q_+(1+2tv)/(1+6q_+ t h). 

For all small h, throughout a fixed neighborhood of b_0 the exact formula is
```
C_h(b) =
  [J(3h(B-b))-J(3hb)]/(6h)
 + 4 integral_0^infinity [-a y + Q(3h(B-b+y))/8]_+ dy.
```
The last integral can equivalently be stopped at y=1, beyond which the bracket is zero. Indeed the strict hypothesis ensures the entire left interval [0,b] remains active, even after subtracting its O(h^beta) digit tail. The right interval [b,B] also remains active since its tail is positive. Their integrals are the two J values. The remainder is exactly the right overshoot beyond B, obtained by putting w=B+y. The digit reflection identities hold on the whole bounded integration window for sufficiently small h. This is the signed version of the clipped-error correction in [Gauss's uniform algorithm](https://github.com/eliottcassidy2000/math/blob/53751a34df617459fbe8ab20aef1e064119f69ba/research/gauss-ferrers-quantile-uniform-second-correction.md).

As b increases, a increases, B decreases, so the J difference is strictly decreasing and the remaining positive-part integral is nonincreasing. The integrated expression is continuous. At b_0 only the right overshoot survives. Leading-zero scaling gives Q(x) comparable to x^beta for small positive x, so this overshoot is bounded both above and below by positive constants times h^(2 beta). On a fixed small neighborhood the slope of the J difference, in the sense of secant bounds, is negative and has magnitude comparable to h^beta: its two arguments remain within fixed positive multiples of h, and B' is bounded. It follows by comparison at b_0 plus a sufficiently large multiple of h^beta that the unique exact zero in this neighborhood satisfies
```
b_* - b_0 = Theta(h^beta) > 0.
```
For the separate fixed-slope version the same proof works, with B constant.

More precisely take a subsequence on which the normalized secondary phase of 3 h b_0 tends to an interior continuity point of Q in [1/3,1]. Put G_h=Q(3 h b_0)/h^beta and a_0=a(b_0). On that subsequence the right overshoot is h^(2 beta)(G_h^2/(32 a_0)+o(1)), by putting y=h^beta z and using the Cantor digit scaling on a bounded z-window. For b-b_0=O(h^beta) the J difference is -h^beta G_h(b-b_0)+o(h^(2 beta)), since the normalized digit tail tends to the same value on both sides of the short displaced window. Here B'=O(t h)=o(1). Therefore
```
(b_*-b_0)/h^beta = G_h/(32 a_0) + o(1).
```
This formula does not assert uniformity across secondary ternary jumps. The unknown overshoot is kept as an exact integral, not replaced by a one-sided value at those jumps. The strict-jump hypothesis is used to keep the left seam uniformly active; equality is not claimed here. This is a synthetic transport theorem, not a prime-gap conclusion.
