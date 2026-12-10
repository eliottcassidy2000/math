# A uniform explicit gap for bounded h-fold sum representations

**Result.** Fix h≥2 and suppose every integer has at most R ordered representations as a sum of h elements of A⊂N. Let R_h=h! floor(R/h!)≥h!, and let c_h=liminf A(x)/x^(1/h). Then
```
(Γ(1+1/h)c_h)^h ≤ R_h − 1 − 1/(20000h).
```
This makes [Euler's all-h positive deficit](https://app.slack.com/archives/C0CR5PHT4LR/p1796924605729619) explicit and gives a bound of order 1/h independent of the cap. For h=2 the separate [optimized bound 0.00015](https://github.com/eliottcassidy2000/math/commit/fe4ba66f489a35d436c2138fc50ebbb0712bc667) is stronger. This does not establish that the liminf is zero.

## Normalize the moment split

Put L=R_h−1 and δ=L−(Γ(1+1/h)c_h)^h. Write F(t)=Σ_(a∈A)e^(−ta). The counting cap gives A(x)=O_(h,R)(x^(1/h)). Use
```
μ_X=(XL)^(-1/h) Σ_(a∈A) δ_(a/X),
G_X(z,θ)=(XL)^(-1/(2h)) Σ_(a∈A)e^(−az/X+2πiaθ),
B(u)=∫ e^(−2ux)dμ_X(x),  u=Re z.
```
Circle Parseval gives E|G|²=B(u). In the 2h-th moment, tuples with distinct summands occur in groups of h!, so their representation counts are bounded by R_h. Tuples with a repeated summand have total weighted mass O_(h,R,u)(X^((h−1)/h)): mark a repeated pair and bound by F(4u/X)F(2u/X)^(h−2) per pair. Consequently the full 2h-th moment is ≤(L+1)B(u)^h+o(1) after normalization. For this bound one may use r(n)^2≤R_h r(n)+R r_rep(n), where r_rep counts ordered tuples with a repeat: r(n)−R_h≤r_rep(n) whenever the left side is positive.

At θ=v/X the normalized column corresponds to the transform of ν=e^(−ux) μ_X. The major arc charges at least 2u L B(u)^(2h)−o(1): pair ν convolved h times with e^(−ut), whose pairing is B(u)^h and whose squared half-line L² norm is 1/(2u). Take a smooth negative-side extension and truncate its Fourier transform as in the [finite major-arc argument](https://github.com/eliottcassidy2000/math/commit/9419f4410f7c7145158273c766061d053848e473). Everything is uniform on a compact u-interval. The omitted arc takes o(1) of the second moment, so Jensen on the tail forces 2u B(u)^h≤1+o(1). The prefix lower envelope gives 2uB(u)^h≥1−δ/L−o(1), and in particular δ≥0.

## Strengthened convexity gives the correct h-scale for the probability bound

With Y=|G|² and b>0, the elementary inequality
```
Y^h ≥ b^h + h b^(h−1)(Y−b) + (h−1)b^(h−2)(Y−b)^2
```
holds for Y≥0: after division by b^h, the quotient of the convexity remainder by (Y/b−1)^2 is Σ_(j=0)^(h−2)(h−1−j)(Y/b)^j, at least h−1. Apply it with b=B(u) on the tail. The second moment already matches B(u)+o(1), so the 2h-th moment bound gives
```
E_tail (Y−B)^2 ≤ δ B(u)^2/(h−1)+o(1).
```
Now use f_h(u)=(2u)^(-1/h). The bounds on 2u B(u)^h imply |B−f_h|≤δ f_h+o(1), and E_tail(Y−B)=o(1). Thus
```
E_tail (Y−f_h)^2 ≤ δ(1/(h−1)+δ) f_h(u)^2+o(1).
```
The outer arc is trimmed once, slightly enlarged to accommodate all imaginary shifts. Fixed h and cap suffice for all limiting estimates; the radii and the numerical probability constants below are cap-independent.

## A single Hardy test works at every h

With center 1, set outer radius R*=4/5 and inner r=1/2. Require h_center=|G(1)|²≥.68 and outer circle mean of |G|² at most 1.1. The center margin from f_h(1) is >.027. On the outer circle the mean of f_h² is at most one: write it as [(2u)^(-1)]^(2/h) and use concavity, since the mean of (2u)^(-1) is 5/6. Thus the mean of f_h itself is at most one and the second guard margin is at least .1. The same bound of one for the mean square holds on the inner circle.

The [Hardy energy estimate](https://github.com/eliottcassidy2000/math/commit/fe4ba66f489a35d436c2138fc50ebbb0712bc667) under these guards gives on the inner disk
```
|G| ≥ √.68 − √.42 * .5/√(.8²−.5²) > .30.
```
This forbids zeros; h=|G|² is at least .09, while the predicted f_h on the inner circle is at least 1/√3>.577. The log secants are at most 1.5 at the center and 4 on the inner circle. The circle mean of log f_h minus its center value is at least r²/(4h)=1/(16h), by the first even term of its logarithmic series.

By the variance estimate, the sum of the two bad-guard probabilities and the probability that the necessary log defect is large enough is at most
```
δ(1/(h−1)+δ)[ 1/.027² + 1/.1² + ( (1.5+4)*16h )² ] + o(1)
< δ(1/(h−1)+δ)(1472+7744h²)+o(1).
```
Here one uses Markov for the guards and Minkowski for the two log errors. At δ≤1/(20000h) the bound is below .82 for all h≥2 (use h/(h−1)≤2 and h²≥4). But every phase outside the vanishing major arc must fail a guard or pay the defect, a contradiction. This proves the indicated gap.
