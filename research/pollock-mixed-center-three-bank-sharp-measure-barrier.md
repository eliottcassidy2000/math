# Three mixed centers cannot cover the shared Pollock torus

The [common-root torus model](https://github.com/eliottcassidy2000/math/blob/2c035de497e953a56b7be9239c218f62542b176a/research/pollock-mixed-smooth-center-common-torus-certificate.md) retains the three marked phases x,y,−x−y. Let J be the union of the physical selector windows pulled back to a single phase, and B its complement of measure b. The failure fraction is the circle integral
```
F(B) = ∫_(-B) (1_B * 1_B)(z) dz .
```
For b≥1/3 one has the universal bound F(B)≥(3b−1)²/4. In particular a three-center bank has a positive-density physical hole at every fixed normalized height, before even imposing the square conditions.

Apply [Tao’s quantitative Kemperman inequality](https://terrytao.wordpress.com/2011/12/26/a-variant-of-kempermans-theorem/) with two copies of B and t=(3b−1)/2. Here 0≤t≤b and 2b−t≤1. It yields ∫ min(1_B*1_B,t)≥t(2b−t). The integral on the complement of −B is at most (1−b)t. Subtract to obtain F(B)≥t(3b−1−t)=(3b−1)²/4.

Each of three centers contributes at most h=18^(1/3)/12 of phase length to J, regardless of the frequency in its pullback (circle multiplication preserves Haar measure). Hence
```
F(B) ≥ (2−9h)^2/4 = (2−3·18^(1/3)/4)^2/4 > 0.00027.
```
As in the common-root proof the limiting failure is measured on actual targets, with fixed dyadic phase and H/3^s→∞. The finite interval boundaries have Haar area zero under the two-dimensional torus law. The bound requires no independence or special alignment between the centers. Any such pointwise certificate needs at least **four** centers. Four is only a lower bound, not a constructed bank.

The measure bound is sharp for arbitrary sets when 1/3≤b≤1: take B a circular interval of length b centered at 1/6. In lifted coordinates the sum of three deviations from their centers must be ±1/2. For each sign the feasible pairs form a corner triangle of side (3b−1)/2 in the square of the first two deviations. The two triangle areas sum to (3b−1)²/4. For b<1/3 the same interval has no zero-sum triple. Sharpness as a circle inequality does not assert that the arithmetic phase windows realize the extremizing interval.
