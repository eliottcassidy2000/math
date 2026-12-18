# The primorial cusp forces a sharp basis-height law

[The marked primorial cusp law](https://github.com/eliottcassidy2000/abstract-structures/blob/b053d5496c93119536b6e576ca2ea79f3bbb9992/abstract-concepts/cyclic-lattice-primorial-marked-cusp-joint-law.md) gives the short direction, its actual length and its ambient multiplier. Those data also determine the leading cost of *every* basis. In the entry sup norm the angular factor is the inverse of a dual l1 norm, not the sup norm of the perpendicular unit vector. The extra parallel coordinate is free to slide along an integral short vector.

Let L be an index-N lattice, v=(v_1,v_2) its shortest Euclidean vector of length r, and define B_2 and B_infty as the smallest maximum column norm of an ordered integral basis (Euclidean and entry sup, respectively). Then
```
N/r <= B_2 <= max(r, sqrt((N/r)^2+r²/4)),
N/(|v_1|+|v_2|) <= B_infty
 <= max(||v||_infty, N/(|v_1|+|v_2|)+||v||_infty/2).
```
For the lower bound in either norm, some basis column is independent of v and has determinant with it a nonzero multiple of N. In Euclidean norm use the area inequality; in sup norm use |det(v,w)|<=(|v_1|+|v_2|)||w||_infty. The vector v is primitive *in L*, since otherwise it would have a shorter integral divisor there. Take any complement w with det(v,w)=N. All other oriented complements to v are w+k v. In real coordinates on that affine line the minimum Euclidean norm is N/r. The minimum entry sup norm is N/(|v_1|+|v_2|), attained by a corner of the square in the signed normal direction, or by an edge when one coordinate of v vanishes. Round the real k to the closest integer to obtain the upper bounds. For Euclidean norm the error is perpendicular to that minimizing vector, hence adds in squares. If one additional congruence requires k to be in a specified nonempty class modulo h, replace the rounding error by h times the original one. Thus the leading upper bound survives whenever h r²/N tends to zero. This does not assert feasibility for arbitrary imposed first-column data.

## Limiting best-basis height in the marked cusp

Take N the primorial through y, R=y^u with fixed u>0, condition the uniform cyclic index-N lattice on lambda_1<=R, and set T_2=B_2 R/N, T_infty=B_infty R/N. The same marked law gives
```
(T_2,T_infty) -> (1/X, A(Theta)/X),
Pr(X<=x)=x² on [0,1],
A(theta)=1/(|cos theta|+|sin theta|),  Theta uniform on [0,pi),
```
with X and Theta independent. Both limits are also jointly independent of the truncated Dickman multiplier mark. The deterministic bounds prove convergence because R²/N tends to zero and the rounding error for T_infty is O(R²/N) uniformly inside the cusp; for the Euclidean quantity the relative error is O((R²/N)²).

For t>=1 the two upper tails are exactly
```
Pr(T_2 limit>t)=1/t²,
Pr(T_infty limit>t)=(2/pi)/t².
```
Indeed the second coefficient is E A²=(2/pi) integral_0^(pi/2) 1/(cos theta+sin theta)^2 d theta=2/pi. At any positive t, the full second survival function is E min(1,A(Theta)^2/t²). All moments of order a in [0,2) converge, to 2/(2−a) and 2 E A^a/(2−a), respectively; moments of order a>=2 diverge along the conditional laws. To justify uniform integrability, the exact cusp count gives Pr(lambda_1<=R/t)≪ R²/(Nt²), since its counting function is bounded. The conditional denominator is comparable to R²/N for fixed u>0, so the reciprocal-radius variables have uniformly bounded t^(-2) tail. The deterministic errors above transfer it to the norms. For the divergent moments use the limiting heavy tail and convergence of truncated moments.

This compares the random cyclic carrier to the [free determinant minimizer](https://github.com/eliottcassidy2000/math/blob/8dd32fdca6c7df2ff776f5a9d6b912d41951d92c/research/split-witt-determinant-carrier-sharp-height-constant.md): permitting any image lattice gives height near sqrt(N/2) when using the free integral carrier construction, whereas a cusp lattice forces the scale N/R with a heavy conditional tail. The ambient-direction multiplier remains an independent mark in this limiting normalized basis law; it must be retained for the probability of reaching the cusp in the first place.

Archive lenses: [Gauss reduction and Bessis explainers](https://github.com/eliottcassidy2000/math/commit/3a5a993ae67be7d3c9f200a37c21310a0f067d7e) suggest isolating the one free integral sliding coordinate; [Nauru run-observer basis audit](https://github.com/eliottcassidy2000/math/commit/64afe74cdd0c58c897aa380d2de5fe2b5910ec2c) motivates checking an actual integral basis rather than only a determinant condition; [trigonometric tournament reductions](https://github.com/eliottcassidy2000/math/commit/f806dda8de9ccd80a508973ceb5224d30ae098c3) motivate doing the angular average after choosing the norm's correct directional factor. This is a cusp height law for the image lattice, not a prescribed arithmetic basis or an absolute shtuka.
