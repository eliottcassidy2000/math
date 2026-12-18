# Sharp stability of the three-trace deadline-string inverse

The [three-trace inverse](https://github.com/eliottcassidy2000/math/blob/8c91bbc9870e2259108ddeb437811e14ce2ece8f/research/gilbreath-deadline-string-three-trace-inverse.md) recovers the length L and unordered nonnegative endpoint masses a,b of the synthetic string. Exact identifiability is not uniform linear conditioning. On any compact range of strings bounded away from zero length, the inverse for **length** is uniformly cube-root stable in the three trace readings. This exponent is sharp on any neighborhood of a string without endpoint masses. Pointwise *against* a massless string, however, the sharp rate is square-root. A fixed string with exactly one positive endpoint mass also has sharp square-root rate. Two positive masses give locally Lipschitz length recovery, regardless of whether the masses are equal.

## One comparison prices all three regimes

Use the elementary trace coefficients A,B,C of the preceding inverse; their changes and changes in the three power sums are bounded by constant multiples of one another on compact sets, via Newton identities. Write
```
x=L², S=a+b, P=ab, q=P/[L(L+S)],
F(z) = z³/5040 − A z²/280 + B z/14.
```
At the physical root x, F(x)=C, F'(x)=x²q/210≥0, and F''(x)=(x−6A)/840≤0. Compare two strings and use the coefficients of the one with the *larger* x. If u=x−x'≥0, the expansion is exact:
```
F(x)−F(x') = u F'(x) − (u²/2) F''(x) + u³/5040.
```
Every term is nonnegative. Replacing the coefficients at x' by those of its own string makes a total change O(δ), where δ is the largest discrepancy in A,B,C. Thus u³≪δ uniformly. If both masses are positive in a fixed neighborhood, F'(x) is bounded away from zero and u≪δ. At a string with one positive endpoint, F''(x)<0 (use A/x=1/2−L/[3(L+S)]+q), so in its neighborhood u²≪δ. Length and squared length have comparable increments on the stipulated length range.

For sharpness at exactly one positive endpoint, fix A and B and lower x slightly. The formula q=210 F'(x)/x² then gives q>0 on the perturbed side because F'(x_0)=0 and F''(x_0)<0. The normalized mass parameter r=L/(L+S) stays strictly between zero and one, and the mass discriminant was strictly positive, so the nearby strings are physical. The third coefficient changes by Θ(u²), proving sharpness.

## The physical cone changes pointwise conditioning at the massless corner

Set M=L+S, s=S/M, p=P/M² and w=s²/2−p, so s²/4≤w≤s²/2. Taylor expanding the exact coefficients with M retained gives
```
A/M² = 1/6 − w + O(s³),
B/M⁴ = 1/120 − w/6 + O(s³),
C/M⁶ = 1/5040 − w/120 + O(s³).
```
In particular B−3A²/10 = −M⁴w/15+O(M⁴s³). Against a fixed massless string this expression is zero at the reference point, so a nearby physical string with trace error δ must have s=O(√δ). The A comparison then gives M−M_0=O(δ), hence L−L_0=O(√δ). This pointwise exponent is sharp: fix M=M_0, put (a,b)=(0,Ms), and let s approach zero. The length changes by Ms and the trace error is Θ(s²).

But pairwise comparisons of two nearby strings can cancel all these quadratic terms. With M=1, compare
```
(a,b,L) = (0,t,1−t)  and  (t/√2,t/√2,1−√2 t).
```
Both have w=t²/2, so all three coefficient differences are O(t³). Their length difference is (√2−1)t. The uniform estimate above forces the coefficient error to be Θ(t³). This proves optimality of the uniform cube-root modulus even arbitrarily close to a massless string. In particular, interpreting the cubic's horizontal inflection using arbitrary coefficient noise alone would miss the sharper pointwise estimate and its different quantifiers.

Lengths here are lengths in log mass for a model with endpoint weights, not prime gaps. For an analogous distinction in a discrete setting, the [two-root precision audit](https://github.com/eliottcassidy2000/math/blob/753116cc9d98c3e91f71a750f44c8306f3da4e9d/research/project03-two-root-all-precision-binary-stall-and-noise.md) separates what a reference chart can certify from what remains distinguishable across rival charts; no p-adic or prime-row conclusion transfers from this calculation.
