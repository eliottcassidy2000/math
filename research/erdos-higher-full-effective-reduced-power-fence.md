# Effective coefficient fences after removing every available power

The [effective pointwise fence](https://github.com/eliottcassidy2000/math/blob/c0af3e04ee7e4e7dde9e59ee5371e83f0e808b36/research/erdos-higher-full-effective-pointwise-remainder-fence.md) applies to *any* integral presentation by a fixed power. Applying it after removing powers from the marked coefficients gives a stronger restriction in the original higher-full coordinates.

Fix r≥3, k≥2 and d≥3 with d dividing r. Write a site as
```
n+i = A_i u_i^r,    A_i = a_i ∏_(j=1)^(r−1) b_(i,j)^(r+j).
```
Here a_i carries the discarded exponents, and b_(i,j) carries exactly the primes of retained exponent j mod r. Let
```
G_d(X) = (log X)^(1/(2d−2)) / (log log X)^((2d−1)/(2d−2)).
γ = (r+d−1)/(d−1).
```
Then, for all but at most one named site,
```
A_i ≫_(r,k) G_d(X)^γ / a_i^(γ−1).
```
For fixed retained fraction the a_i are bounded. At r=3 this raises the log exponent in the original coefficient from **1/4 to 5/8**, with log-log denominator exponent 25/8. At r=6, using d=3 raises the log exponent to **1**, with denominator (log log X)^5. Neither estimate gives an all-start upper bound.

## The reduced coefficient carries the right obstruction

Put e_j=j mod d. Absorb all d-th powers into the root. The reduced d-th-power coefficient is
```
C_(i,d) = B_rem,d(a_i) ∏ b_(i,j)^e_j,
B_rem,d(a) = ∏_(p^v∥a) p^(v mod d).
```
The presentation n+i=C_(i,d) w_i^d is exact. The cited pair-height bound at exponent d therefore says that two C_(i,d) cannot both be below c_(r,k) G_d(X). Since e_j≤d−1 and r+j≥r+e_j, we have r+j≥γe_j (also when e_j=0), and B_rem,d(a_i)≤a_i. Thus for every good site
```
A_i/a_i ≥ (C_(i,d)/a_i)^γ.
```
This yields the displayed fence. If the retained remainders at a specified site are restricted to a named set S, replace γ by min_(j∈S,e_j≠0) (r+j)/e_j. If there is no such j then C_(i,d)≤a_i. In the bounded-discard stratum, at most one site can have all its retained exponents divisible by d once X is effectively large. This tests simultaneous supports, not just individual height. For instance at r=6 it rules out two sites whose only allowed r-remainders are 0 and 3; the ordinary r=6 empty-support test would miss these.

## A shared block budget

If the r-full block retains at least a 1/Q fraction, the small-prime seam gives ∏a_i≪_(r,k)Q. Let D_i=∏_(j≥1)b_(i,j), the radical of the physical exponent remainder. From C_(i,d)≤a_i D_i^(d−1) on the k−1 good sites, and separately by the stronger coefficient inequality above, we obtain
```
∏ D_i ≫ G_d(X)^((k−1)/(d−1)) / Q^(1/(d−1)),
∏ A_i ≫ G_d(X)^(γ(k−1)) / Q^(γ−1).
```
This absorbs the single exceptional site without having to guess its position or charge each discarded cofactor independently. It is a lower budget on the changing remainder bank, not a contradiction at the needed scales.

Conceptually the [secondary remainder law](https://github.com/eliottcassidy2000/math/blob/d73455f21c7fbb35f7e405a24b9b65f16d80e7bf/research/erdos-higher-full-remainder-second-layer-tail.md) suggests keeping the actual site residue, [the support-sensitive switch](https://github.com/eliottcassidy2000/math/blob/9f1e120a6812603e450907827ade302fc78bb58c/research/erdos935-higher-full-marked-remainder-support-refinement.md) suggests pricing only the named channels that survive, and [the common dyadic Pell projection](https://github.com/eliottcassidy2000/math/blob/1fabac9de4f64f32a4ba73e3f71effe684a6e358/research/erdos935-dyadic-projection-with-exact-collision-register.md) suggests moving powers between registers before applying the bound. Here no local prime addresses are resampled.
