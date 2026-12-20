# The smooth zero and the balancing atom share an exact limiting derivative

In the cell-scale Gaussian regime p/k→a>0, let u(a) be the smooth zero offset and t(a) the balancing atom fraction. The [smooth-zero formula](https://github.com/eliottcassidy2000/math/blob/f8ceb3f483b73659be04e82939837cb439f8472f/research/gilbreath-curvature-zero-cell-scale-weight.md) and [atom law](https://github.com/eliottcassidy2000/math/blob/98c63fffd95a9ea9a5463a835be831e086d387bf/research/euler-gilbreath-switch-atom-cell-scale-weight.md) imply an exact identity for the limiting profiles:

    (a u(a))' = 1/2−t(a),     u(a) = 1/2−(1/a)∫_0^a t(v) dv.

Indeed a u(a)=log(2 sinh(a/2)/a), whose derivative is (1/2)coth(a/2)−1/a. Since t decreases strictly from 1/2 to 0, u increases strictly from 0 to 1/2; also

    0<u(a)<1/2−t(a),    a u'(a)=1/2−t(a)−u(a).

A sharper shape fact: u is strictly concave on a>0. Write F(a)=a u(a), so u(a)=∫_0^1 F'(as) ds. It suffices to show F'''(a)<0. With x=a/2 this is equivalent to sinh³ x > x³ cosh x. The logarithmic derivative of the ratio is 3coth x−3/x−tanh x. Its sign is the sign of x(2+cosh(2x))−(3/2)sinh(2x). That last function vanishes at zero and has derivative 2[1−cosh(2x)+x sinh(2x)] = 4 sinh x [x cosh x−sinh x]>0. Thus the ratio strictly increases from one and the concavity follows. In particular the smooth zero slows continuously as it approaches the switch, rather than accelerating near it.

There is also a direct conversion from a measured atom-limit curve to the smooth-zero curve: take its average over all weight ratios from zero to the target and subtract from one half. This relates two limiting Gaussian observables, not finite empirical prime data.
