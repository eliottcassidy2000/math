# A mixed Fourier localizer gives a 16.67 long-spectrum coefficient

Let T_k be the shortest normalized horizon for exact cancellation on {0,δ,…,kδ}. Combining the [triangular phase hole](https://github.com/eliottcassidy2000/math/blob/b0578bb1d07301db8d14ed7fdb5231a79b5e6108/research/littlewood-artin-many-harmonics-triangular-hole-bound.md) and the [hexagonal Fourier support](https://github.com/eliottcassidy2000/math/blob/c15ce7fa0403a0fb1272f7fdc725b1af898aa53b/research/weil-artin-hexagonal-localizer-horizon-constant.md) is more effective if the localizer uses a third, mixed cosine. The resulting explicit bound is

    limsup_(k→∞) k(4π−T_k) <= 4 sqrt(295/17) < 16.664.

The pure parabolic ellipse already gives 12 sqrt(2). The leading coefficient and its existence remain open (the independent construction gives a liminf of at least 4π).

## Match the shapes

Write A=2π−x and B=2π−y for deficits of the phase representatives. At horizon T the open triangle A>0,B>0,A+B<g=4π−T is missing. For a center (c,c) use the nonnegative loss
```
L(a,b) = [3−cos(a)−cos(b)−cos(a+b)]/2,
(a,b)=(A−c,B−c).
```
It has a unique zero on the phase torus. Near zero the loss is (a,b) M (a,b)^t /2 + O((|a|+|b|)^4), with M=[[1,1/2],[1/2,1]]. All three cosine shifts have hex radius one. The unit ellipse for the dual coefficient norm z^t M^(-1)z lies in the unit hexagon, as in the earlier hexagonal localizer.

Put R=floor((k−1)/2), use coefficient q(n) proportional to f(n/R) with squared norm one, and set
```
f(z)=(1−t)(1−2t/5) for t=z^t M^(-1)z<=1, and zero otherwise.
```
Use the corresponding trigonometric polynomial Q centered at (c,c). Translating does not change the constant coefficient of the loss times |Q|². This coefficient is (1/4) times the sum of squared differences in the three shifts e_1,e_2,e_1+e_2. As R→∞ it is (γ+o(1))/R² where
```
γ = (1/2) int (grad f)^t M (grad f) / int f²
  = 2 int_0^1 t[( (1−t)(1−2t/5) )']² dt
       / int_0^1 [(1−t)(1−2t/5)]² dt
  = (59/75)/(34/125) = 295/102.
```
The Riemann-sum argument is valid for the Lipschitz profile, with the ellipse boundary a null set; after the linear change to the unit disk the mixed energy is ordinary Euclidean energy.

## A test with positive mean confined to the hole

Fix any η>0. The set L<(γ+η)/R² lies, after translating to its center, inside the ellipse with quadratic radius sqrt(2(γ+2η))/R for all large R: first the two individual cosine terms localize to a shrinking neighborhood modulo 2π, then the Taylor estimate controls the quadratic norm. The three normals e_1,e_2,e_1+e_2 all have squared dual support length 4/3 for M^(-1). Therefore choose c=(2/sqrt(3))*sqrt(2(γ+2η))/R with an arbitrarily small extra margin. The loss sublevel fits inside A>0,B>0,A+B<3c, with no wraparound. If the clock left a triangle with g>=3c, then ((γ+η)/R²−L)|Q|² would be nonpositive on its entire support. Its constant coefficient is positive, however, and its Fourier support lies in H_(2R+1)⊆H_k, a contradiction to exactness. Send η and the margin to zero and use k/R→2 to obtain 4 sqrt(6γ)=4 sqrt(295/17).

The mixed a+b shift is a legal measured frequency, not an extra observation. It lets the spatial ellipse touch all three sides of the missing triangle at equal cost. This concerns finite spectral readout, not the arithmetic divisor step.
